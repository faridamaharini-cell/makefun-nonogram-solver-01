// BP prototype for nonograms: row/col factors via scaled forward-backward.
// Validates marginals against brute force, then solves a puzzle by
// BP + agreement decimation + DFS backtracking.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

// ---------- line factor ----------
// States: 0 = gap before block 0; then per block j: B(j,1..len), gap after.
// to0[s], to1[s]: next state on cell value 0/1, -1 if impossible.
function buildLine(L, clue) {
  const k = clue.length;
  const to0 = [], to1 = [];
  let idx = 0;
  const gap = [0];
  idx = 1;
  const blk = [];
  for (let j = 0; j < k; j++) {
    blk[j] = [0];
    for (let t = 1; t <= clue[j]; t++) blk[j][t] = idx++;
    gap[j + 1] = idx++;
  }
  const S = idx, end = gap[k];
  // Valid end states: trailing gap, or the last block ending exactly at the line end.
  const ends = [end];
  if (k > 0) ends.push(blk[k - 1][clue[k - 1]]);
  for (let s = 0; s < S; s++) { to0[s] = -1; to1[s] = -1; }
  for (let j = 0; j < k; j++) {
    const g = gap[j];
    to0[g] = g; to1[g] = blk[j][1];
    for (let t = 1; t < clue[j]; t++) to1[blk[j][t]] = blk[j][t + 1];
    to0[blk[j][clue[j]]] = gap[j + 1];
  }
  to0[end] = end;
  return { L, clue, S, to0, to1, start: 0, end, ends, q: new Float64Array(L) };
}

// Marginals P(cell filled) under the line factor given incoming q[c] = P(filled)
// from the other direction. Returns {marg, logZ} or null on contradiction.
function lineMarginals(st, q) {
  const { L, S, to0, to1, start, ends } = st;
  if (!st.alpha) { st.alpha = new Float64Array((L + 1) * S); st.beta = new Float64Array((L + 1) * S); st.scale = new Float64Array(L); }
  const alpha = st.alpha, scale = st.scale;
  alpha.fill(0);
  alpha[start] = 1;
  let logZ = 0;
  for (let c = 0; c < L; c++) {
    const base = c * S, nb = (c + 1) * S;
    const q1 = q[c], q0 = 1 - q[c];
    let ssum = 0;
    for (let s = 0; s < S; s++) {
      const a = alpha[base + s];
      if (a === 0) continue;
      const n0 = to0[s], n1 = to1[s];
      if (n0 >= 0) alpha[nb + n0] += a * q0;
      if (n1 >= 0) alpha[nb + n1] += a * q1;
    }
    for (let s = 0; s < S; s++) ssum += alpha[nb + s];
    if (!(ssum > 0)) return null;
    for (let s = 0; s < S; s++) alpha[nb + s] /= ssum;
    scale[c] = ssum;
    logZ += Math.log(ssum);
  }
  const beta = st.beta;
  beta.fill(0);
  for (const e of ends) beta[L * S + e] = 1;
  for (let c = L - 1; c >= 0; c--) {
    const base = c * S, nb = (c + 1) * S;
    const q1 = q[c], q0 = 1 - q[c];
    const sc = scale[c];
    for (let s = 0; s < S; s++) {
      let v = 0;
      const n0 = to0[s], n1 = to1[s];
      if (n0 >= 0) v += q0 * beta[nb + n0];
      if (n1 >= 0) v += q1 * beta[nb + n1];
      beta[base + s] = v / sc;
    }
  }
  const marg = new Float64Array(L);
  let aEnd = 0;
  for (const e of ends) aEnd += alpha[L * S + e];
  if (!(aEnd > 0)) return null;
  for (let c = 0; c < L; c++) {
    const base = c * S, nb = (c + 1) * S;
    const q1 = q[c], q0 = 1 - q[c];
    let m1 = 0, m0 = 0;
    for (let s = 0; s < S; s++) {
      const a = alpha[base + s];
      if (a === 0) continue;
      const n0 = to0[s], n1 = to1[s];
      if (n0 >= 0) m0 += a * q0 * beta[nb + n0];
      if (n1 >= 0) m1 += a * q1 * beta[nb + n1];
    }
    const denom = scale[c] * aEnd;
    marg[c] = m1 / denom;
  }
  return { marg, logZ: logZ + Math.log(aEnd) };
}

// ---------- brute force validation ----------
function bruteMarginals(L, clue, q) {
  // enumerate all 2^L grids (L<=20), weight by clue match * prod q
  const marg = new Float64Array(L);
  let Z = 0;
  const clueOf = (bits) => {
    const out = [];
    let run = 0;
    for (let i = 0; i < L; i++) {
      if (bits[i]) run++;
      else if (run > 0) { out.push(run); run = 0; }
    }
    if (run > 0) out.push(run);
    return out;
  };
  const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
  for (let m = 0; m < (1 << L); m++) {
    const bits = new Array(L);
    let w = 1;
    for (let i = 0; i < L; i++) { bits[i] = (m >> i) & 1; w *= bits[i] ? q[i] : 1 - q[i]; }
    if (w === 0) continue;
    if (!same(clueOf(bits), clue)) continue;
    Z += w;
    for (let i = 0; i < L; i++) if (bits[i]) marg[i] += w;
  }
  if (Z === 0) return null;
  for (let i = 0; i < L; i++) marg[i] /= Z;
  return { marg, logZ: Math.log(Z) };
}

function testMarginals() {
  let ok = true;
  const rnd = (seed) => { let s = seed; return () => (s = (s * 1103515245 + 12345) & 0x7fffffff) / 0x7fffffff; };
  const rand = rnd(12345);
  for (let t = 0; t < 200; t++) {
    const L = 4 + Math.floor(rand() * 12);
    // random clue: blocks that fit
    const clue = [];
    let rem = L;
    while (rem > 2 && rand() < 0.7) {
      const len = 1 + Math.floor(rand() * Math.min(4, rem - 1));
      clue.push(len);
      rem -= len + 1;
    }
    const q = new Float64Array(L);
    for (let i = 0; i < L; i++) q[i] = 0.02 + rand() * 0.96;
    const st = buildLine(L, clue);
    const a = lineMarginals(st, q);
    const b = bruteMarginals(L, clue, q);
    if ((a === null) !== (b === null)) { console.log('NULL MISMATCH', L, clue, a, b); ok = false; continue; }
    if (a === null) continue;
    for (let i = 0; i < L; i++) {
      if (Math.abs(a.marg[i] - b.marg[i]) > 1e-9) {
        console.log('MARG MISMATCH', L, clue, 'cell', i, a.marg[i], b.marg[i]); ok = false;
      }
    }
    if (Math.abs(a.logZ - b.logZ) > 1e-6) { console.log('LOGZ MISMATCH', L, clue, a.logZ, b.logZ); ok = false; }
  }
  console.log('marginal validation:', ok ? 'PASS' : 'FAIL');
}


// ---------- BP solver ----------
function sigmoid(x) { return 1 / (1 + Math.exp(-x)); }
function logit(p) { p = Math.min(0.999999, Math.max(0.000001, p)); return Math.log(p / (1 - p)); }

function makeSolver(p) {
  const { W, H, rows, cols } = p;
  const N = W * H;
  const rowSt = rows.map((c) => buildLine(W, c));
  const colSt = cols.map((c) => buildLine(H, c));
  const lr = new Float64Array(N);
  const lc = new Float64Array(N);
  const fixed = new Int8Array(N); // 0 free, 1 filled, 2 empty
  let dpCalls = 0;

  // Residual-style BP: a line is recomputed only when its incoming q changed
  // by >1e-4 since its last compute; otherwise its stored marginals/messages
  // are reused. Backtracking needs no extra state: the skip check compares
  // the current q against the stored one, so stale lines recompute exactly
  // when their inputs changed.
  const rowQ = rows.map(() => new Float64Array(W).fill(-1));
  const colQ = cols.map(() => new Float64Array(H).fill(-1));
  const rowMarg = rows.map(() => new Float64Array(W));
  const colMarg = cols.map(() => new Float64Array(H));
  function bpRun(maxIter = 25, tol = 0.01) {
    for (let it = 0; it < maxIter; it++) {
      let maxD = 0;
      let anyComputed = false;
      for (let y = 0; y < H; y++) {
        const q = rowSt[y].q;
        let changed = false;
        for (let x = 0; x < W; x++) {
          const c = y * W + x;
          q[x] = fixed[c] === 1 ? 1 - 1e-9 : fixed[c] === 2 ? 1e-9 : sigmoid(lc[c]);
          if (Math.abs(q[x] - rowQ[y][x]) > 0.0001) changed = true;
        }
        if (!changed) continue;
        anyComputed = true;
        const r = lineMarginals(rowSt[y], q);
        dpCalls++;
        if (!r) return false;
        rowQ[y].set(q);
        rowMarg[y].set(r.marg);
        for (let x = 0; x < W; x++) {
          const c = y * W + x;
          if (fixed[c]) continue;
          let nl = logit(r.marg[x]) - lc[c];
          nl = Math.max(-25, Math.min(25, nl));
          const d = Math.abs(nl - lr[c]);
          if (d > maxD) maxD = d;
          lr[c] = 0.5 * lr[c] + 0.5 * nl;
        }
      }
      for (let x = 0; x < W; x++) {
        const q = colSt[x].q;
        let changed = false;
        for (let y = 0; y < H; y++) {
          const c = y * W + x;
          q[y] = fixed[c] === 1 ? 1 - 1e-9 : fixed[c] === 2 ? 1e-9 : sigmoid(lr[c]);
          if (Math.abs(q[y] - colQ[x][y]) > 0.0001) changed = true;
        }
        if (!changed) continue;
        anyComputed = true;
        const r = lineMarginals(colSt[x], q);
        dpCalls++;
        if (!r) return false;
        colQ[x].set(q);
        colMarg[x].set(r.marg);
        for (let y = 0; y < H; y++) {
          const c = y * W + x;
          if (fixed[c]) continue;
          let nl = logit(r.marg[y]) - lr[c];
          nl = Math.max(-25, Math.min(25, nl));
          const d = Math.abs(nl - lc[c]);
          if (d > maxD) maxD = d;
          lc[c] = 0.5 * lc[c] + 0.5 * nl;
        }
      }
      if (maxD < tol) return true;
      if (!anyComputed) return true;
    }
    return true;
  }

  function belief(c) { return sigmoid(lr[c] + lc[c]); }

  function verifyGrid(g) {
    const clueOf = (get, n) => {
      const out = [];
      let run = 0;
      for (let i = 0; i < n; i++) {
        if (get(i)) run++;
        else if (run > 0) { out.push(run); run = 0; }
      }
      if (run > 0) out.push(run);
      return out;
    };
    const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
    for (let y = 0; y < H; y++) if (!same(clueOf((x) => g[y * W + x] === 1, W), rows[y])) return false;
    for (let x = 0; x < W; x++) if (!same(clueOf((y) => g[y * W + x] === 1, H), cols[x])) return false;
    return true;
  }

  let nodes = 0;
  let NODE_LIMIT = 2000;
  function dfs() {
    nodes++;
    if (nodes > NODE_LIMIT || dpCalls > 300000) return null;
    if (!bpRun()) return null;
    for (;;) {
      let changed = false;
      for (let c = 0; c < N; c++) {
        if (fixed[c]) continue;
        const b = belief(c);
        if (b > 0.999 || b < 0.001) { fixed[c] = b > 0.5 ? 1 : 2; changed = true; }
      }
      if (!changed) break;
      if (!bpRun()) return null;
    }
    let best = -1, bestConf = -1, all = true;
    for (let c = 0; c < N; c++) {
      if (fixed[c]) continue;
      all = false;
      const conf = Math.abs(belief(c) - 0.5);
      if (conf > bestConf) { bestConf = conf; best = c; }
    }
    if (all) {
      const g = new Int8Array(N);
      for (let c = 0; c < N; c++) g[c] = fixed[c];
      return verifyGrid(g) ? g : null;
    }
    const b = belief(best);
    const first = b > 0.5 ? 1 : 2;
    for (const v of [first, 3 - first]) {
      const fs = fixed.slice(), rs = lr.slice(), cs = lc.slice();
      fixed[best] = v;
      const res = dfs();
      if (res) return res;
      fixed.set(fs); lr.set(rs); lc.set(cs);
      if (nodes > NODE_LIMIT) return null;
    }
    return null;
  }

  return {
    solve(limit = 2000) { NODE_LIMIT = limit; nodes = 0; dpCalls = 0; return dfs(); },
    partial() { const g = new Int8Array(N); for (let c = 0; c < N; c++) g[c] = fixed[c] === 1 ? 1 : 2; return g; },
    stats: () => ({ nodes, dpCalls }),
  };
}


// Exact nonogram solver: DP line propagation, root probing, completion-branching search.
// Reads /input/<id>/puzzle.txt, writes /output/<id>/solution.txt ('#' filled, '.' empty).
// Deterministic: every budget is a count of line solves, never the clock, so two
// runs write the same bytes. A set's ten puzzles share one work budget.

const U = 0, F = 1, E = 2;
let WORK = 0;
let LIMIT = 1500000;
let PROBE_CAP = 250000;

// One line solved exactly: `line` against `clue`. Writes every cell all consistent
// placements agree on into `out`, answers 1, or 0 when no placement fits.
function lineSolve(line, clue, out) {
  const L = line.length, k = clue.length, W = L + 1;
  const preE = new Int32Array(W), preF = new Int32Array(W);
  for (let i = 0; i < L; i++) {
    preE[i + 1] = preE[i] + (line[i] === E ? 1 : 0);
    preF[i + 1] = preF[i] + (line[i] === F ? 1 : 0);
  }
  const noE = (a, b) => preE[b] - preE[a] === 0;
  const noF = (a, b) => preF[b] - preF[a] === 0;
  // fwd[j*W+i]: blocks 0..j-1 fit in [0,i). bwd[j*W+i]: blocks j.. fit in [i,L).
  const fwd = new Uint8Array((k + 1) * W), bwd = new Uint8Array((k + 1) * W);
  for (let i = 0; i <= L; i++) fwd[i] = noF(0, i) ? 1 : 0;
  for (let j = 1; j <= k; j++) {
    const len = clue[j - 1], b = j * W, pb = (j - 1) * W;
    for (let i = 1; i <= L; i++) {
      let ok = line[i - 1] !== F && fwd[b + i - 1] ? 1 : 0;
      if (!ok) {
        const s = i - len;
        if (s >= 0 && noE(s, i)) {
          ok = j === 1 ? (fwd[s] ? 1 : 0)
            : (s >= 1 && line[s - 1] !== F && fwd[pb + s - 1] ? 1 : 0);
        }
      }
      fwd[b + i] = ok;
    }
  }
  if (!fwd[k * W + L]) return 0;
  for (let i = 0; i <= L; i++) bwd[k * W + i] = noF(i, L) ? 1 : 0;
  for (let j = k - 1; j >= 0; j--) {
    const len = clue[j], b = j * W, nb = (j + 1) * W;
    for (let i = L - 1; i >= 0; i--) {
      let ok = line[i] !== F && bwd[b + i + 1] ? 1 : 0;
      if (!ok) {
        const e = i + len;
        if (e <= L && noE(i, e)) {
          ok = j === k - 1 ? (bwd[k * W + e] ? 1 : 0)
            : (e < L && line[e] !== F && bwd[nb + e + 1] ? 1 : 0);
        }
      }
      bwd[b + i] = ok;
    }
  }
  const canE = new Uint8Array(L);
  for (let c = 0; c < L; c++) {
    if (line[c] === F) continue;
    for (let j = 0; j <= k; j++) {
      if (fwd[j * W + c] && bwd[j * W + c + 1]) { canE[c] = 1; break; }
    }
  }
  const mark = new Int32Array(W);
  for (let j = 0; j < k; j++) {
    const len = clue[j], b = j * W;
    for (let s = 0; s + len <= L; s++) {
      if (!noE(s, s + len)) continue;
      const left = j === 0 ? (fwd[s] ? 1 : 0)
        : (s >= 1 && line[s - 1] !== F && fwd[b + s - 1] ? 1 : 0);
      if (!left) continue;
      const e = s + len;
      const right = j === k - 1 ? (bwd[k * W + e] ? 1 : 0)
        : (e < L && line[e] !== F && bwd[(j + 1) * W + e + 1] ? 1 : 0);
      if (!right) continue;
      mark[s]++; mark[e]--;
    }
  }
  let run = 0;
  for (let c = 0; c < L; c++) {
    run += mark[c];
    if (line[c] === F) { out[c] = F; continue; }
    if (line[c] === E) { out[c] = E; continue; }
    const f = run > 0, e = canE[c] === 1;
    if (!f && !e) return 0;
    out[c] = f && e ? U : f ? F : E;
  }
  return 1;
}

// The grid's clues all satisfied (a full grid only).
function verify(p, g) {
  const { W, H, rows, cols } = p;
  const clueOf = (get, n) => {
    const out = [];
    let run = 0;
    for (let i = 0; i < n; i++) {
      if (get(i)) run++;
      else if (run > 0) { out.push(run); run = 0; }
    }
    if (run > 0) out.push(run);
    return out;
  };
  const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
  for (let y = 0; y < H; y++) {
    if (!same(clueOf((x) => g[y * W + x] === F, W), rows[y])) return false;
  }
  for (let x = 0; x < W; x++) {
    if (!same(clueOf((y) => g[y * W + x] === F, H), cols[x])) return false;
  }
  return true;
}

// Line solving to a fixed point from the dirty lines given. 0 stuck, 1 solved,
// 2 contradiction. Mutates g, dr, dc.
function propagate(p, g, dr, dc) {
  const { W, H, rows, cols } = p;
  const rb = new Int8Array(W), ro = new Int8Array(W);
  const cb = new Int8Array(H), co = new Int8Array(H);
  for (;;) {
    let moved = false;
    for (let y = 0; y < H; y++) {
      if (!dr[y]) continue;
      dr[y] = 0;
      for (let x = 0; x < W; x++) rb[x] = g[y * W + x];
      if (++WORK > LIMIT) return 0;
      if (!lineSolve(rb, rows[y], ro)) return 2;
      for (let x = 0; x < W; x++) {
        if (ro[x] !== rb[x]) { g[y * W + x] = ro[x]; dc[x] = 1; moved = true; }
      }
    }
    for (let x = 0; x < W; x++) {
      if (!dc[x]) continue;
      dc[x] = 0;
      for (let y = 0; y < H; y++) cb[y] = g[y * W + x];
      if (++WORK > LIMIT) return 0;
      if (!lineSolve(cb, cols[x], co)) return 2;
      for (let y = 0; y < H; y++) {
        if (co[y] !== cb[y]) { g[y * W + x] = co[y]; dr[y] = 1; moved = true; }
      }
    }
    if (!moved) break;
  }
  for (let i = 0; i < g.length; i++) if (!g[i]) return 0;
  return verify(p, g) ? 1 : 2;
}

function allDirty(p) {
  return [new Uint8Array(p.H).fill(1), new Uint8Array(p.W).fill(1)];
}

// Probing: every unknown cell tried both ways on a copy; a value that
// contradicts is ruled out, cells both trials agree on are set. 0 stuck,
// 1 solved, 2 contradiction. Stops at the probe cap.
function probe(p, g, cap) {
  const { W, H } = p;
  const startWork = WORK;
  const [dr0, dc0] = allDirty(p);
  let st = propagate(p, g, dr0, dc0);
  if (st !== 0) return st;
  for (let moved = true; moved;) {
    moved = false;
    for (let cell = 0; cell < g.length; cell++) {
      if (g[cell] !== U) continue;
      if (WORK - startWork > cap || WORK > LIMIT) return 0;
      const y = (cell / W) | 0, x = cell % W;
      const gf = g.slice(); gf[cell] = F;
      const drF = new Uint8Array(H), dcF = new Uint8Array(W);
      drF[y] = 1; dcF[x] = 1;
      const sf = propagate(p, gf, drF, dcF);
      if (sf === 1) { g.set(gf); return 1; }
      const ge = g.slice(); ge[cell] = E;
      const drE = new Uint8Array(H), dcE = new Uint8Array(W);
      drE[y] = 1; dcE[x] = 1;
      const se = propagate(p, ge, drE, dcE);
      if (se === 1) { g.set(ge); return 1; }
      if (sf === 2 && se === 2) return 2;
      if (sf === 2) { g.set(ge); moved = true; continue; }
      if (se === 2) { g.set(gf); moved = true; continue; }
      let ch = false;
      const drA = new Uint8Array(H), dcA = new Uint8Array(W);
      for (let i = 0; i < g.length; i++) {
        if (g[i] === U && gf[i] !== U && gf[i] === ge[i]) {
          g[i] = gf[i]; ch = true;
          drA[(i / W) | 0] = 1; dcA[i % W] = 1;
        }
      }
      if (ch) {
        moved = true;
        const s2 = propagate(p, g, drA, dcA);
        if (s2 !== 0) return s2;
      }
    }
  }
  return 0;
}

// Up to `cap` placements of `clue` on `line` (block starts each), in order.
function lineOptions(line, clue, cap) {
  const L = line.length, k = clue.length;
  const preE = new Int32Array(L + 1), preF = new Int32Array(L + 1);
  for (let i = 0; i < L; i++) {
    preE[i + 1] = preE[i] + (line[i] === E ? 1 : 0);
    preF[i + 1] = preF[i] + (line[i] === F ? 1 : 0);
  }
  const noE = (a, b) => preE[b] - preE[a] === 0;
  const noF = (a, b) => preF[b] - preF[a] === 0;
  const room = new Int32Array(k + 1);
  for (let j = k - 1; j >= 0; j--) room[j] = room[j + 1] + clue[j] + 1;
  const found = [];
  const starts = new Int32Array(k);
  const rec = (j, pos) => {
    if (found.length >= cap) return;
    if (j === k) {
      if (noF(pos, L)) found.push(Array.from(starts));
      return;
    }
    const len = clue[j], maxS = L - room[j] + 1;
    for (let s = j === 0 ? pos : pos + 1; s <= maxS; s++) {
      if (!noF(pos, s)) break;
      if (!noE(s, s + len)) continue;
      starts[j] = s;
      rec(j + 1, s + len);
      if (found.length >= cap) return;
    }
  };
  rec(0, 0);
  return found;
}

// Depth-first search for one solution. Works on copies; null when the budget runs out.
function dfs(p, g, dr, dc) {
  if (WORK > LIMIT) return null;
  const st = propagate(p, g, dr, dc);
  if (st === 2) return null;
  if (st === 1) return g;
  const { W, H, rows, cols } = p;
  let bi = -1, bt = 0, bn = Infinity, bf = -1;
  for (let y = 0; y < H; y++) {
    let n = 0, f = -1;
    for (let x = 0; x < W; x++) if (!g[y * W + x]) { n++; if (f < 0) f = y * W + x; }
    if (n > 0 && n < bn) { bn = n; bi = y; bt = 0; bf = f; }
  }
  for (let x = 0; x < W; x++) {
    let n = 0, f = -1;
    for (let y = 0; y < H; y++) if (!g[y * W + x]) { n++; if (f < 0) f = y * W + x; }
    if (n > 0 && n < bn) { bn = n; bi = x; bt = 1; bf = f; }
  }
  const line = new Int8Array(bt === 0 ? W : H);
  if (bt === 0) for (let x = 0; x < W; x++) line[x] = g[bi * W + x];
  else for (let y = 0; y < H; y++) line[y] = g[y * W + bi];
  const clue = bt === 0 ? rows[bi] : cols[bi];
  const opts = lineOptions(line, clue, 9);
  if (opts.length === 0) return null;
  if (opts.length <= 8) {
    for (const o of opts) {
      const g2 = g.slice();
      const ln = new Int8Array(bt === 0 ? W : H).fill(E);
      for (let j = 0; j < clue.length; j++) {
        for (let c = o[j]; c < o[j] + clue[j]; c++) ln[c] = F;
      }
      const dr2 = new Uint8Array(H), dc2 = new Uint8Array(W);
      if (bt === 0) {
        for (let x = 0; x < W; x++) {
          if (g2[bi * W + x] !== ln[x]) { g2[bi * W + x] = ln[x]; dc2[x] = 1; }
        }
      } else {
        for (let y = 0; y < H; y++) {
          if (g2[y * W + bi] !== ln[y]) { g2[y * W + bi] = ln[y]; dr2[y] = 1; }
        }
      }
      const r = dfs(p, g2, dr2, dc2);
      if (r) return r;
      if (WORK > LIMIT) return null;
    }
    return null;
  }
  for (const v of [F, E]) {
    const g2 = g.slice();
    g2[bf] = v;
    const dr2 = new Uint8Array(H), dc2 = new Uint8Array(W);
    dr2[(bf / W) | 0] = 1; dc2[bf % W] = 1;
    const r = dfs(p, g2, dr2, dc2);
    if (r) return r;
    if (WORK > LIMIT) return null;
  }
  return null;
}

function solveDFS_raw(p) {
  const g = new Int8Array(p.W * p.H);
  const st = probe(p, g, PROBE_CAP);
  if (st === 1) return g;
  if (st === 2) return g;
  const [dr, dc] = allDirty(p);
  return dfs(p, g, dr, dc) || g;
}

// ---------- solve one puzzle: BP first, DFS fallback, partial grid last ----------
let DFS_TOTAL = 0;
const DFS_GLOBAL = 240000;
function solvePuzzle(p) {
  const s = makeSolver(p);
  let g = s.solve(500);
  if (g) return g;
  if (DFS_TOTAL < DFS_GLOBAL) {
    WORK = 0; LIMIT = 120000; PROBE_CAP = 250000;
    const dg = solveDFS_raw(p);
    DFS_TOTAL += WORK;
    let unk = 0;
    for (let c = 0; c < dg.length; c++) if (dg[c] === 0) unk++;
    if (unk === 0 && verify(p, dg)) return dg;
    const bg = s.partial();
    let bunk = 0;
    for (let c = 0; c < bg.length; c++) if (bg[c] === 0) bunk++;
    return unk <= bunk ? dg : bg;
  }
  return s.partial();
}

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
for (const id of readdirSync(I).sort()) {
  const lines = readFileSync(join(I, id, 'puzzle.txt'), 'utf8').trim().split('\n');
  const [W, H] = lines[0].split(' ').map(Number);
  const clue = (l) => (l.trim() === '0' ? [] : l.trim().split(/\s+/).map(Number));
  const p = {
    W, H,
    rows: lines.slice(1, 1 + H).map(clue),
    cols: lines.slice(1 + H, 1 + H + W).map(clue),
  };
  const g = solvePuzzle(p);
  const out = [];
  for (let y = 0; y < H; y++) {
    let s = '';
    for (let x = 0; x < W; x++) s += g[y * W + x] === F ? '#' : '.';
    out.push(s);
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), out.join('\n') + '\n');
}
