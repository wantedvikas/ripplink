// core.js: hide a short text in a photo's brightness, read it back from a camera picture.
// Used by hide.html and read.html in the browser and by bench.mjs in Node. No libraries, no AI.
/*
  Hide
  - The photo is cut into square cells of P px. Each cell gets a faint plaid ripple, sin(2πs)·sin(2πt) across the cell,
    added for bit 1 and subtracted for bit 0. It is stronger in busy parts of the photo and weaker in flat ones.
    Where the photo itself already pushes the cell the wrong way, that cell gets a little more ripple (informed embedding).
  - 28 x 28 cells make one tile: 32 sync bits + 94 Reed–Solomon bytes (61 bytes of text; 32 extra bytes fix up to 16 wrong ones).
    The tile repeats over the whole photo, so every part of the photo carries the whole message.
  Read
  - Square the fine detail of the camera picture. The ripple's energy then forms a grid of peaks in its FFT,
    which gives the cell size and angle with no border or corner marks.
  - Find where the cells start, read each cell's sign, and add all tiles together.
  - Try the 4 rotations and 28 x 28 shifts against the sync bits; Reed–Solomon fixes the rest.
*/

export const TILE = 28, CELLS = TILE * TILE, NSYNC = 32, RS_N = 94, RS_K = 62, MAX_BYTES = RS_K - 1;

// ---------- Reed–Solomon over GF(256), polynomial 0x11d, first root α^0 ----------
const EXP = new Uint8Array(512), LOG = new Uint8Array(256);
for (let i = 0, x = 1; i < 255; i++) { EXP[i] = x; LOG[x] = i; x <<= 1; if (x & 256) x ^= 0x11d; }
for (let i = 255; i < 512; i++) EXP[i] = EXP[i - 255];
const mul = (a, b) => (a && b ? EXP[LOG[a] + LOG[b]] : 0);
const inv = a => EXP[255 - LOG[a]];
const GEN = (() => {                                        // Π (x + α^i), highest power first
  let g = [1];
  for (let i = 0; i < RS_N - RS_K; i++) { const r = new Array(g.length + 1).fill(0); g.forEach((c, j) => { r[j] ^= c; r[j + 1] ^= mul(c, EXP[i]); }); g = r; }
  return g;
})();

export function rsEncode(msg) {
  const out = new Uint8Array(RS_N); out.set(msg);
  for (let i = 0; i < RS_K; i++) { const c = out[i]; if (c) for (let j = 1; j < GEN.length; j++) out[i + j] ^= mul(GEN[j], c); }
  out.set(msg);
  return out;
}

export function rsDecode(r) {                                // returns the corrected codeword, or null
  const n = RS_N, ns = RS_N - RS_K, c = Uint8Array.from(r);
  const syn = w => { const S = new Uint8Array(ns); for (let j = 0; j < ns; j++) { let v = 0; for (let i = 0; i < n; i++) v = mul(v, EXP[j]) ^ w[i]; S[j] = v; } return S; };
  const S = syn(c);
  if (S.every(v => !v)) return c;
  let C = [1], B = [1], L = 0, m = 1, b = 1;                 // Berlekamp–Massey, lowest power first
  for (let k = 0; k < ns; k++) {
    let d = S[k];
    for (let i = 1; i <= L; i++) d ^= mul(C[i] || 0, S[k - i]);
    if (!d) { m++; continue; }
    const T = C.slice(), f = mul(d, inv(b));
    while (C.length < B.length + m) C.push(0);
    for (let i = 0; i < B.length; i++) C[i + m] ^= mul(f, B[i]);
    if (2 * L <= k) { L = k + 1 - L; B = T; b = d; m = 1; } else m++;
  }
  if (2 * L > ns) return null;
  const pos = [];                                            // Chien: error at power e when Λ(α^-e) = 0
  for (let e = 0; e < n; e++) { const xi = EXP[(255 - e) % 255]; let v = 0; for (let i = C.length - 1; i >= 0; i--) v = mul(v, xi) ^ (C[i] || 0); if (!v) pos.push(e); }
  if (pos.length !== L) return null;
  const O = new Uint8Array(ns);                              // Ω = S·Λ mod x^ns
  for (let i = 0; i < ns; i++) for (let j = 0; j <= i && j < C.length; j++) O[i] ^= mul(C[j], S[i - j]);
  for (const e of pos) {                                     // Forney: Y = X·Ω(X⁻¹)/Λ'(X⁻¹)
    const X = EXP[e], xi = EXP[(255 - e) % 255], x2 = mul(xi, xi);
    let om = 0; for (let i = ns - 1; i >= 0; i--) om = mul(om, xi) ^ O[i];
    let dl = 0; for (let i = 1, p = 1; i < C.length; i += 2, p = mul(p, x2)) dl ^= mul(C[i], p);
    if (!dl) return null;
    c[n - 1 - e] ^= mul(mul(X, om), inv(dl));
  }
  return syn(c).every(v => !v) ? c : null;
}

// ---------- the tile: where every bit sits ----------
function rng(s) { return () => { s = (s + 0x6d2b79f5) | 0; let t = Math.imul(s ^ (s >>> 15), 1 | s); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
const R = rng(20261225);
const PERM = Array.from({ length: CELLS }, (_, i) => i);
for (let i = CELLS - 1; i > 0; i--) { const j = Math.floor(R() * (i + 1)); [PERM[i], PERM[j]] = [PERM[j], PERM[i]]; }
const SYNC = Array.from({ length: NSYNC }, () => (R() < 0.5 ? -1 : 1));
const WHITE = Array.from({ length: RS_N * 8 }, () => (R() < 0.5 ? 1 : 0));   // so repeated letters don't make a visible pattern
const md = v => ((v % TILE) + TILE) % TILE;

export function tileFor(text) {                              // Int8Array(784) of ±1, index row*28+col
  const data = new TextEncoder().encode(text);
  if (data.length > MAX_BYTES) throw new Error(`Message is ${data.length} bytes, the most is ${MAX_BYTES}`);
  const msg = new Uint8Array(RS_K); msg[0] = data.length; msg.set(data, 1);
  const code = rsEncode(msg), t = new Int8Array(CELLS);
  for (let k = 0; k < NSYNC; k++) t[PERM[k]] = SYNC[k];
  for (let k = 0; k < RS_N * 8; k++) t[PERM[NSYNC + k]] = ((code[k >> 3] >> (7 - (k & 7))) & 1) ^ WHITE[k] ? 1 : -1;
  return t;
}

// F: Float32Array(784) of cell readings in camera grid order (b*28+a). Tries 4 rotations x 784 shifts.
const MAPS = [(a, b) => [a, b], (a, b) => [b, -a], (a, b) => [-a, -b], (a, b) => [-b, a]];
// Live camera: line this frame's tile up with the running sum (4 turns x 784 shifts), add it in, and read the sum.
function combine(acc, F) {
  let rms = 0; for (const v of F) rms += v * v; rms = Math.sqrt(rms / CELLS) || 1;
  const f = F.map(v => v / rms);
  if (!acc.tile) { acc.tile = f; acc.frames = 1; return null; }
  let best = -Infinity, bg = null;
  for (let r = 0; r < 4; r++) {
    const G = new Float32Array(CELLS), sg = r & 1 ? -1 : 1;
    for (let b = 0; b < TILE; b++) for (let a = 0; a < TILE; a++) { const [x, y] = MAPS[r](a, b); G[md(y) * TILE + md(x)] = sg * f[b * TILE + a]; }
    for (let dy = 0; dy < TILE; dy++) for (let dx = 0; dx < TILE; dx++) {
      let s = 0; for (let y = 0; y < TILE; y++) for (let x = 0; x < TILE; x++) s += acc.tile[md(y + dy) * TILE + md(x + dx)] * G[y * TILE + x];
      if (s > best) { best = s; bg = { G, dx, dy }; }
    }
  }
  const n = acc.frames, sum = new Float32Array(CELLS);
  if (best / CELLS < 0.08 * n) { acc.tile = f; acc.frames = 1; return null; }   // doesn't match the earlier frames: start over
  for (let y = 0; y < TILE; y++) for (let x = 0; x < TILE; x++) { const k = md(y + bg.dy) * TILE + md(x + bg.dx); sum[k] = acc.tile[k] + bg.G[y * TILE + x]; }
  acc.tile = sum; acc.frames = Math.min(n + 1, 8);
  if (n >= 8) for (let k = 0; k < CELLS; k++) acc.tile[k] *= 7 / 8;   // keep the last ~8 frames
  const r = readTile(acc.tile);
  return r.text ? { ...r, frames: n + 1 } : null;
}

export function readTile(F) {
  let rms = 0; for (const v of F) rms += v * v; rms = Math.sqrt(rms / CELLS) || 1;
  const tries = [];
  for (let r = 0; r < 4; r++) {
    const G = new Float32Array(CELLS), sg = r & 1 ? -1 : 1;  // a quarter turn flips the ripple's sign
    for (let b = 0; b < TILE; b++) for (let a = 0; a < TILE; a++) { const [x, y] = MAPS[r](a, b); G[md(y) * TILE + md(x)] = sg * F[b * TILE + a] / rms; }
    for (let dy = 0; dy < TILE; dy++) for (let dx = 0; dx < TILE; dx++) {
      let s = 0;
      for (let k = 0; k < NSYNC; k++) { const p = PERM[k]; s += SYNC[k] * G[md(((p / TILE) | 0) + dy) * TILE + md((p % TILE) + dx)]; }
      tries.push({ s: s / NSYNC, G, dx, dy, r });
    }
  }
  tries.sort((p, q) => q.s - p.s);
  for (const t of tries.slice(0, 48)) {                      // the right lineup has a clearly high sync score; the rest is noise
    const code = new Uint8Array(RS_N);
    for (let k = 0; k < RS_N * 8; k++) {
      const p = PERM[NSYNC + k], v = t.G[md(((p / TILE) | 0) + t.dy) * TILE + md((p % TILE) + t.dx)];
      if ((v > 0 ? 1 : 0) ^ WHITE[k]) code[k >> 3] |= 128 >> (k & 7);
    }
    const ok = rsDecode(code);
    if (!ok || ok[0] > MAX_BYTES) continue;
    let fixed = 0; for (let i = 0; i < RS_N; i++) if (ok[i] !== code[i]) fixed++;
    try { return { text: new TextDecoder('utf-8', { fatal: true }).decode(ok.subarray(1, 1 + ok[0])), sync: t.s, rot: t.r, fixedBytes: fixed }; } catch { /* not text, keep trying */ }
  }
  return { text: null, sync: tries[0].s };
}

// ---------- image helpers ----------
export function luminance(px, W, H, ch = 4) {
  const Y = new Float32Array(W * H);
  for (let i = 0; i < W * H; i++) Y[i] = 0.2126 * px[i * ch] + 0.7152 * px[i * ch + 1] + 0.0722 * px[i * ch + 2];
  return Y;
}
function boxMean(a, W, H, r) {
  const I = new Float64Array((W + 1) * (H + 1)), out = new Float32Array(W * H);
  for (let y = 0; y < H; y++) { let row = 0; for (let x = 0; x < W; x++) { row += a[y * W + x]; I[(y + 1) * (W + 1) + x + 1] = I[y * (W + 1) + x + 1] + row; } }
  for (let y = 0; y < H; y++) for (let x = 0; x < W; x++) {
    const x0 = Math.max(0, x - r), x1 = Math.min(W, x + r + 1), y0 = Math.max(0, y - r), y1 = Math.min(H, y + r + 1);
    out[y * W + x] = (I[y1 * (W + 1) + x1] - I[y0 * (W + 1) + x1] - I[y1 * (W + 1) + x0] + I[y0 * (W + 1) + x0]) / ((x1 - x0) * (y1 - y0));
  }
  return out;
}

// ---------- hide ----------
// px: RGBA (ch 4) or RGB (ch 3) bytes. Returns a new Uint8ClampedArray with the message inside.
export function embed(px, W, H, text, o = {}) {
  const P = o.P ?? 12, A0 = o.strength ?? 3, KMAX = o.kmax ?? 2.5, ch = o.ch ?? 4;
  const tile = tileFor(text), Y = luminance(px, W, H, ch), N = W * H;
  const m = boxMean(Y, W, H, 3), Y2 = new Float32Array(N); for (let i = 0; i < N; i++) Y2[i] = Y[i] * Y[i];
  const m2 = boxMean(Y2, W, H, 3), amp = new Float32Array(N);
  for (let i = 0; i < N; i++) amp[i] = A0 * Math.min(2, 0.4 + Math.sqrt(Math.max(0, m2[i] - m[i] * m[i])) / 10);   // busy parts hide more
  const wave = Float32Array.from({ length: P }, (_, i) => Math.sin((2 * Math.PI * (i + 0.5)) / P));
  const out = new Uint8ClampedArray(px), delta = new Float32Array(N);
  for (let cy = 0; cy * P < H; cy++) for (let cx = 0; cx * P < W; cx++) {
    const bit = tile[(cy % TILE) * TILE + (cx % TILE)], xe = Math.min(W, cx * P + P), ye = Math.min(H, cy * P + P);
    let pw = 0, ww = 0, aw = 0;
    for (let y = cy * P; y < ye; y++) for (let x = cx * P; x < xe; x++) { const w = wave[x - cx * P] * wave[y - cy * P], i = y * W + x; pw += w * Y[i]; ww += w * w; aw += amp[i] * w * w; }
    if (!ww) continue;
    const k = Math.max(1, Math.min(KMAX, (A0 - bit * (pw / ww)) / (aw / ww)));   // the photo's own push on this cell, made up for
    for (let y = cy * P; y < ye; y++) for (let x = cx * P; x < xe; x++) { const i = y * W + x; delta[i] = k * amp[i] * bit * wave[x - cx * P] * wave[y - cy * P]; }
  }
  for (let i = 0; i < N; i++) { const d = delta[i]; out[i * ch] = px[i * ch] + d; out[i * ch + 1] = px[i * ch + 1] + d; out[i * ch + 2] = px[i * ch + 2] + d; }
  return out;
}

// ---------- read ----------
function fft(re, im, n) {
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit;
    if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const a = (-2 * Math.PI) / len, wr = Math.cos(a), wi = Math.sin(a), h = len >> 1;
    for (let i = 0; i < n; i += len) {
      let cr = 1, ci = 0;
      for (let j = 0; j < h; j++) {
        const p = i + j, q = p + h, tr = re[q] * cr - im[q] * ci, ti = re[q] * ci + im[q] * cr;
        re[q] = re[p] - tr; im[q] = im[p] - ti; re[p] += tr; im[p] += ti;
        const nr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = nr;
      }
    }
  }
}
function fft2(re, im, S) {
  const r = new Float64Array(S), i = new Float64Array(S);
  for (let y = 0; y < S; y++) { const row = re.subarray(y * S, y * S + S), irow = im.subarray(y * S, y * S + S); fft(row, irow, S); }
  for (let x = 0; x < S; x++) {
    for (let y = 0; y < S; y++) { r[y] = re[y * S + x]; i[y] = im[y * S + x]; }
    fft(r, i, S);
    for (let y = 0; y < S; y++) { re[y * S + x] = r[y]; im[y * S + x] = i[y]; }
  }
}

// Finds the cell grid in the centre S x S square. Returns grid guesses [{ E1, E2, pk }] (cell vectors in camera px), best first.
// Per size band: keep only detail near the ripple's frequency, square it, even out busy and flat areas,
// then the FFT of that shows the cell grid as peaks.
// acc (optional, live camera): keeps a running average of each band's spectrum over recent frames, so camera noise fades
// and the grid's peaks stay (they don't move when the hand shakes a little).
export function lattice(g, W, H, S, dbg, acc) {
  const x0 = (W - S) >> 1, y0 = (H - S) >> 1, N = S * S;
  const han = Float64Array.from({ length: S }, (_, i) => 0.5 - 0.5 * Math.cos((2 * Math.PI * i) / S));
  const Cr = new Float64Array(N), Ci = new Float64Array(N);
  let mu = 0; for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) mu += g[(y0 + y) * W + x0 + x]; mu /= N;
  for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) Cr[y * S + x] = (g[(y0 + y) * W + x0 + x] - mu) * han[x] * han[y];
  fft2(Cr, Ci, S);
  const out = [];
  let band = 0;
  for (let p0 = 4.5; p0 < 16; p0 *= 1.45, band++) {          // cells of p0 .. 1.45·p0 camera px
    if (acc?.band != null && band !== acc.band) continue;    // live: the grid was found in this band a moment ago, skip the others
    const mask = bandMask(S, p0), re = new Float64Array(N), im = new Float64Array(N);
    for (let i = 0; i < N; i++) { const m = mask[i]; if (m) { re[i] = Cr[i] * m; im[i] = -Ci[i] * m; } }
    fft2(re, im, S);                                         // back to pixels (conjugate trick; only the real part is used)
    const e = new Float32Array(N); let em = 0;
    for (let i = 0; i < N; i++) { e[i] = re[i] * re[i]; em += e[i]; } em /= N;
    const loc = boxMean(e, S, S, 8);
    let mean = 0; for (let i = 0; i < N; i++) { re[i] = e[i] / (loc[i] + em * 0.05); im[i] = 0; mean += re[i]; } mean /= N;
    for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) re[y * S + x] = (re[y * S + x] - mean) * han[x] * han[y];
    fft2(re, im, S);
    let M = new Float32Array(N); for (let i = 0; i < N; i++) M[i] = re[i] * re[i] + im[i] * im[i];
    if (acc) { const key = `${S}:${band}`, prev = acc[key]; if (prev) for (let i = 0; i < N; i++) M[i] = prev[i] = prev[i] * 0.65 + M[i] * 0.35; else acc[key] = M.slice(); }
    for (let i = 0; i < N; i++) M[i] = Math.sqrt(M[i]);
    const at = (kx, ky) => M[md2(ky, S) * S + md2(kx, S)];
    const pk = (kx, ky) => {                                 // how far the peak stands above its surroundings, in their own spread (averaging frames shrinks the spread)
      let s1 = 0, s2 = 0, nb = 0;
      for (let dy = -6; dy <= 6; dy++) for (let dx = -6; dx <= 6; dx++) if (Math.max(Math.abs(dx), Math.abs(dy)) > 2) { const v = at(kx + dx, ky + dy); s1 += v; s2 += v * v; nb++; }
      const m = s1 / nb, sd = Math.sqrt(Math.max(1e-12, s2 / nb - m * m));
      return (at(kx, ky) - m) / sd;
    };
    const rmin = ((2 * S) / (p0 * 1.45)) * 0.93, rmax = ((2 * Math.SQRT2 * S) / p0) * 1.07;   // axis peaks at 2/cell, diagonal ones at 2√2/cell
    const cands = [];
    for (let ky = 0; ky <= rmax; ky++) for (let kx = -Math.floor(rmax); kx <= rmax; kx++) {
      if (ky === 0 && kx <= 0) continue;
      const rr = Math.hypot(kx, ky); if (rr < rmin || rr > rmax || rr > S / 2 - 6) continue;
      const v = at(kx, ky); let top = true;
      for (let dy = -1; dy <= 1 && top; dy++) for (let dx = -1; dx <= 1; dx++) if ((dx || dy) && at(kx + dx, ky + dy) > v) { top = false; break; }
      if (top) cands.push({ kx, ky, v });
    }
    cands.sort((p, q) => q.v - p.v);
    const top = cands.slice(0, 40).map(c => ({ ...c, pk: pk(c.kx, c.ky) })).sort((p, q) => q.pk - p.pk).slice(0, 16);
    let best = null;
    for (let i = 0; i < top.length; i++) for (let j = i + 1; j < top.length; j++) {
      const p = top[i], q = top[j], lp = Math.hypot(p.kx, p.ky), lq = Math.hypot(q.kx, q.ky);
      if (Math.abs(p.kx * q.kx + p.ky * q.ky) / (lp * lq) > 0.2 || lp / lq > 1.2 || lq / lp > 1.2) continue;   // a square grid: same length, 90°
      if (!best || p.pk + q.pk > best.s) best = { s: p.pk + q.pk, p, q };
    }
    if (!best) continue;
    {                                                        // diagonal pair? then the half-sums are the real cell axes
      const { p, q } = best, h1 = { kx: Math.round((p.kx + q.kx) / 2), ky: Math.round((p.ky + q.ky) / 2) }, h2 = { kx: Math.round((p.kx - q.kx) / 2), ky: Math.round((p.ky - q.ky) / 2) };
      const peakAt = c => { let bx = c.kx, by = c.ky; for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) if (at(c.kx + dx, c.ky + dy) > at(bx, by)) { bx = c.kx + dx; by = c.ky + dy; } return { kx: bx, ky: by, pk: pk(bx, by) }; };
      const a1 = peakAt(h1), a2 = peakAt(h2), lim = 0.4 * Math.min(p.pk, q.pk);
      if (Math.hypot(a1.kx, a1.ky) >= rmin * 0.68 && a1.pk > lim && a2.pk > lim) best = { s: best.s, p: a1, q: a2 };
    }
    const refine = ({ kx, ky }) => {
      const v0 = at(kx, ky), dxp = (at(kx - 1, ky) - at(kx + 1, ky)) / (2 * (at(kx - 1, ky) - 2 * v0 + at(kx + 1, ky)) || 1);
      const dyp = (at(kx, ky - 1) - at(kx, ky + 1)) / (2 * (at(kx, ky - 1) - 2 * v0 + at(kx, ky + 1)) || 1);
      return [(kx + Math.max(-0.5, Math.min(0.5, dxp))) / S, (ky + Math.max(-0.5, Math.min(0.5, dyp))) / S];
    };
    const f1 = refine(best.p), f2 = refine(best.q), det = f1[0] * f2[1] - f1[1] * f2[0];
    const E1 = [(2 * f2[1]) / det, (-2 * f2[0]) / det];      // spatial grid = inverse of the frequency grid; the squared ripple repeats every half cell
    let E2 = [(-2 * f1[1]) / det, (2 * f1[0]) / det];
    if (E1[0] * E2[1] - E1[1] * E2[0] < 0) E2 = [-E2[0], -E2[1]];
    out.push({ E1, E2, pk: [best.p.pk, best.q.pk], s: best.s, band });
    if (dbg) (dbg.bands ??= []).push({ p0: +p0.toFixed(1), top: top.slice(0, 4).map(c => [c.kx, c.ky, +c.pk.toFixed(1)]), pick: [best.p.kx, best.p.ky, best.q.kx, best.q.ky] });
  }
  return out.sort((p, q) => q.s - p.s);
}
const md2 = (v, n) => ((v % n) + n) % n;
const masks = new Map();
function bandMask(S, p0) {                                   // ring band-pass around √2/cell, soft edges; same for every frame, so made once
  const key = `${S}:${p0}`; if (masks.has(key)) return masks.get(key);
  const lo = Math.SQRT2 / (p0 * 1.45) / 1.12, hi = (Math.SQRT2 / p0) * 1.12, m = new Float32Array(S * S);
  for (let ky = 0; ky < S; ky++) for (let kx = 0; kx < S; kx++) {
    const fx = (kx < S / 2 ? kx : kx - S) / S, fy = (ky < S / 2 ? ky : ky - S) / S, f = Math.hypot(fx, fy);
    m[ky * S + kx] = f < lo * 0.85 || f > hi * 1.15 ? 0 : f < lo ? Math.sin((Math.PI / 2) * (f - lo * 0.85) / (lo * 0.15)) ** 2 : f > hi ? Math.cos((Math.PI / 2) * (f - hi) / (hi * 0.15)) ** 2 : 1;
  }
  masks.set(key, m); return m;
}

// A grid map M (3x3, row-major) takes cell coords (a, b) to camera px; it can be a full perspective map.
const apply = (M, a, b) => { const z = M[6] * a + M[7] * b + M[8]; return [(M[0] * a + M[1] * b + M[2]) / z, (M[3] * a + M[4] * b + M[5]) / z]; };
const shift = (M, u, v) => [M[0], M[1], M[0] * u + M[1] * v + M[2], M[3], M[4], M[3] * u + M[4] * v + M[5], M[6], M[7], M[6] * u + M[7] * v + M[8]];

function cellReader(g, W, H, n = 5) {
  const S_ = [], T_ = [], w_ = []; let ww = 0;
  for (let k = 0; k < n; k++) for (let l = 0; l < n; l++) {
    const s = (k + 0.5) / n, t = (l + 0.5) / n, w = Math.sin(2 * Math.PI * s) * Math.sin(2 * Math.PI * t);
    S_.push(s); T_.push(t); w_.push(w); ww += w * w;
  }
  const np = S_.length;
  return (M, a, b) => {                                      // the cell's ripple reading, divided by how busy the cell is
    let acc = 0, s1 = 0, s2 = 0;
    for (let i = 0; i < np; i++) {
      const A = a + S_[i], B = b + T_[i], z = M[6] * A + M[7] * B + M[8];
      const x = (M[0] * A + M[1] * B + M[2]) / z - 0.5, y = (M[3] * A + M[4] * B + M[5]) / z - 0.5;   // pixel i covers i..i+1
      if (!(x >= 0 && y >= 0 && x < W - 1 && y < H - 1)) return NaN;
      const xi = x | 0, yi = y | 0, fx = x - xi, fy = y - yi, j = yi * W + xi;
      const v = (g[j] * (1 - fx) + g[j + 1] * fx) * (1 - fy) + (g[j + W] * (1 - fx) + g[j + W + 1] * fx) * fy;
      acc += w_[i] * v; s1 += v; s2 += v * v;
    }
    const c = acc / ww, busy = Math.max(0, s2 / np - (s1 / np) ** 2 - (c * c) / 4);   // spread not explained by the ripple
    return c / Math.sqrt(busy + 1);
  };
}

// Least-squares grid map from points [a, b, x, y, weight]; affine when there are few points.
function fitMap(pts, persp) {
  let ma = 0, mb = 0, mx = 0, my = 0, sw = 0;
  for (const [a, b, x, y, w] of pts) { ma += w * a; mb += w * b; mx += w * x; my += w * y; sw += w; }
  ma /= sw; mb /= sw; mx /= sw; my /= sw;
  let ka = 0, kx = 0; for (const [a, b, x, y, w] of pts) { ka += w * (Math.abs(a - ma) + Math.abs(b - mb)); kx += w * (Math.abs(x - mx) + Math.abs(y - my)); }
  ka = ka / sw || 1; kx = kx / sw || 1;
  const n = persp ? 8 : 6, A = Array.from({ length: n }, () => new Float64Array(n + 1));
  const add = (row, rhs, w) => { for (let i = 0; i < n; i++) { for (let j = 0; j < n; j++) A[i][j] += w * row[i] * row[j]; A[i][n] += w * row[i] * rhs; } };
  for (const [a0, b0, x0, y0, w] of pts) {
    const a = (a0 - ma) / ka, b = (b0 - mb) / ka, x = (x0 - mx) / kx, y = (y0 - my) / kx;
    add(persp ? [a, b, 1, 0, 0, 0, -a * x, -b * x] : [a, b, 1, 0, 0, 0], x, w);
    add(persp ? [0, 0, 0, a, b, 1, -a * y, -b * y] : [0, 0, 0, a, b, 1], y, w);
  }
  for (let i = 0; i < n; i++) A[i][i] += 1e-9;
  for (let c = 0; c < n; c++) {                              // Gauss–Jordan
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
    [A[c], A[p]] = [A[p], A[c]];
    if (Math.abs(A[c][c]) < 1e-12) return null;
    for (let r = 0; r < n; r++) if (r !== c) { const f = A[r][c] / A[c][c]; for (let k = c; k <= n; k++) A[r][k] -= f * A[c][k]; }
  }
  const h = A.map((row, i) => row[n] / row[i]), N = persp ? [...h, 1] : [...h, 0, 0, 1];
  // undo the normalisation: M = Tx⁻¹ · N · Ta
  const Ta = [1 / ka, 0, -ma / ka, 0, 1 / ka, -mb / ka, 0, 0, 1], Tx = [kx, 0, mx, 0, kx, my, 0, 0, 1];
  const mm = (P, Q) => Array.from({ length: 9 }, (_, i) => { const r = (i / 3) | 0, c = i % 3; return P[r * 3] * Q[c] + P[r * 3 + 1] * Q[3 + c] + P[r * 3 + 2] * Q[6 + c]; });
  return mm(Tx, mm(N, Ta));
}

// g: luminance Float32Array W x H (a camera frame or photo). Returns { text, info }.
export function decode(g, W, H, o = {}) {
  const big = Math.min(W, H) >= 1024 ? 1024 : Math.min(W, H) >= 512 ? 512 : 256;
  let last = { text: null, info: { stage: 'no ripple found' } };
  for (const S of o.S ? [o.S] : [big, 512, 256].filter((v, i, a) => v <= big && a.indexOf(v) === i)) {   // a smaller square copes better with a tilted phone
    for (const L of lattice(g, W, H, S, null, o.acc).slice(0, o.tries ?? 2)) {
      if (o.acc && Math.min(...L.pk) < 4.5) { o.acc.band = null; last = { text: null, info: { cell: +Math.hypot(...L.E1).toFixed(2), peak: L.pk.map(v => +v.toFixed(1)) } }; break; }   // live: no clear grid yet, take the next frame sooner
      if (o.acc) o.acc.band = L.band;
      last = readGrid(g, W, H, L, o); if (last.text) return last;
    }
  }
  return last;
}

function readGrid(g, W, H, L, o) {
  const { E1, E2 } = L, read = cellReader(g, W, H), cx = W / 2, cy = H / 2, STEP = 8, HALF = 4;
  const patch = (M, a0, b0, r, du, dv) => { let s = 0, n = 0; for (let b = b0 - r; b <= b0 + r; b++) for (let a = a0 - r; a <= a0 + r; a++) { const c = read(M, a + du, b + dv); if (c === c) { s += Math.abs(c); n++; } } return n > (2 * r + 1) ** 2 / 2 ? s / n : NaN; };
  // 1. where the cells start: the offset at which all tiles near the centre agree with each other (photo detail never does)
  let M = [E1[0], E2[0], cx, E1[1], E2[1], cy, 0, 0, 1], bu = 0, bv = 0, bs = -1;
  const R2 = 24, agree = (u, v) => {
    const F = new Float32Array(CELLS), cnt = new Float32Array(CELLS); let e = 0;
    for (let b = -R2; b <= R2; b++) for (let a = -R2; a <= R2; a++) { const c = read(M, a + u, b + v); if (c === c) { const k = md(b) * TILE + md(a); F[k] += c; cnt[k]++; e += c * c; } }
    let coh = 0; for (let k = 0; k < CELLS; k++) if (cnt[k]) coh += (F[k] * F[k]) / cnt[k];
    return e ? coh / e : 0;
  };
  for (let u = 0; u < 1; u += 1 / 8) for (let v = 0; v < 1; v += 1 / 8) { const s = agree(u, v); if (s > bs) { bs = s; bu = u; bv = v; } }
  for (let step = 1 / 32; step > 1 / 100; step /= 2) { const u0 = bu, v0 = bv; for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) { const s = agree(u0 + i * step, v0 + j * step); if (s > bs) { bs = s; bu = u0 + i * step; bv = v0 + j * step; } } }
  M = shift(M, bu, bv);
  // 2. follow the grid outwards ring by ring, refitting the map, so a tilted phone stays on the cells.
  //    A patch is matched against the tile read so far (sign and all), so plain background or photo detail can't fool it.
  const T = new Float32Array(CELLS), tn = new Float32Array(CELLS);
  const addPatch = (a0, b0) => { for (let b = b0 - HALF; b < b0 + HALF; b++) for (let a = a0 - HALF; a < a0 + HALF; a++) { const c = read(M, a, b); if (c === c) { const k = md(b) * TILE + md(a); T[k] += c; tn[k]++; } } };
  for (let b = -R2; b < R2; b += STEP) for (let a = -R2; a < R2; a += STEP) addPatch(a + HALF, b + HALF);
  const match = (a0, b0, du, dv) => { let s = 0, n = 0; for (let b = b0 - HALF; b < b0 + HALF; b++) for (let a = a0 - HALF; a < a0 + HALF; a++) { const c = read(M, a + du, b + dv), k = md(b) * TILE + md(a); if (c === c && tn[k]) { s += c * Math.sign(T[k]); n++; } } return n > 2 * HALF * HALF ? s / n : NaN; };
  const pts = [[0, 0, ...apply(M, 0, 0), 1]], good = new Set(['0,0']), ref = match(0, 0, 0, 0);
  for (let ring = 1; ring < 40; ring++) {
    const found = [];
    for (let j = -ring; j <= ring; j++) for (let i = -ring; i <= ring; i++) {
      if (Math.max(Math.abs(i), Math.abs(j)) !== ring) continue;
      const a0 = i * STEP, b0 = j * STEP;
      let best = -1, du = 0, dv = 0;
      const R = ring > 2 ? 1 : 2;                             // after two rings the fitted map predicts well, so search less
      for (let p = -R; p <= R; p++) for (let q = -R; q <= R; q++) { const s = match(a0, b0, p / 8, q / 8); if (s > best) { best = s; du = p / 8; dv = q / 8; } }
      if (!(best > 0.3 * ref)) continue;
      { const u0 = du, v0 = dv; for (let p = -1; p <= 1; p++) for (let q = -1; q <= 1; q++) { const s = match(a0, b0, u0 + p / 16, v0 + q / 16); if (s > best) { best = s; du = u0 + p / 16; dv = v0 + q / 16; } } }
      found.push([a0, b0, ...apply(M, a0 + du, b0 + dv), best / ref, i, j]);
    }
    if (!found.length) break;
    for (const f of found) { pts.push(f.slice(0, 5)); good.add(`${f[5]},${f[6]}`); }
    M = fitMap(pts, ring >= 2) ?? M;
    for (const f of found) addPatch(f[0], f[1]);
  }
  // 3. add up every cell near a patch that followed well
  const F = new Float32Array(CELLS), cnt = new Float32Array(CELLS);
  let used = 0;
  for (const key of good) {
    const [i, j] = key.split(',').map(Number);
    for (let b = j * STEP - HALF; b < j * STEP + HALF; b++) for (let a = i * STEP - HALF; a < i * STEP + HALF; a++) {
      const c = read(M, a, b); if (c === c) { const k = md(b) * TILE + md(a); F[k] += c; cnt[k]++; used++; }
    }
  }
  for (let k = 0; k < CELLS; k++) F[k] = cnt[k] ? F[k] / cnt[k] : 0;
  let res = readTile(F);
  if (!res.text && o.acc) res = combine(o.acc, F) ?? res;     // live camera: add this frame's cell readings to the earlier ones
  if (o.dbg) Object.assign(o.dbg, { F, M, patches: good.size, pts });
  return { text: res.text, info: { cell: +Math.hypot(...E1).toFixed(2), angle: +((Math.atan2(E1[1], E1[0]) * 180) / Math.PI).toFixed(1), peak: L.pk.map(v => +v.toFixed(1)), patches: good.size, cells: used, sync: +res.sync.toFixed(2), fixedBytes: res.fixedBytes, frames: res.frames ?? 1 } };
}
