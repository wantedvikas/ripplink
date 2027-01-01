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

// er: byte positions known to be unreliable (erasures). Fixes e wrong bytes plus f erasures when 2e + f <= 32.
export function rsDecode(r, er = []) {                       // returns the corrected codeword, or null
  const n = RS_N, ns = RS_N - RS_K, c = Uint8Array.from(r), f = er.length;
  const syn = w => { const S = new Uint8Array(ns); for (let j = 0; j < ns; j++) { let v = 0; for (let i = 0; i < n; i++) v = mul(v, EXP[j]) ^ w[i]; S[j] = v; } return S; };
  const S = syn(c);
  if (S.every(v => !v)) return c;
  if (f > ns) return null;
  let G = [1];                                               // erasure locator Γ(x) = Π (1 + X·x), X = α^power of each erased byte
  for (const i of er) { const X = EXP[n - 1 - i], t = [...G, 0]; for (let j = 0; j < G.length; j++) t[j + 1] ^= mul(G[j], X); G = t; }
  const Q = new Uint8Array(ns);                              // Forney syndromes: S·Γ mod x^ns; from index f on they see the errors only
  for (let i = 0; i < ns; i++) for (let j = 0; j <= i && j < G.length; j++) Q[i] ^= mul(G[j], S[i - j]);
  let C = [1], B = [1], L = 0, m = 1, b = 1;                 // Berlekamp–Massey on Q[f..], lowest power first
  for (let k = 0; k < ns - f; k++) {
    let d = Q[f + k];
    for (let i = 1; i <= L; i++) d ^= mul(C[i] || 0, Q[f + k - i]);
    if (!d) { m++; continue; }
    const T = C.slice(), u = mul(d, inv(b));
    while (C.length < B.length + m) C.push(0);
    for (let i = 0; i < B.length; i++) C[i + m] ^= mul(u, B[i]);
    if (2 * L <= k) { L = k + 1 - L; B = T; b = d; m = 1; } else m++;
  }
  if (2 * L + f > ns) return null;
  const P = new Array(C.length + G.length - 1).fill(0);     // errata locator: errors x erasures
  for (let i = 0; i < C.length; i++) for (let j = 0; j < G.length; j++) P[i + j] ^= mul(C[i] || 0, G[j]);
  C = P;
  const pos = [];                                            // Chien: error at power e when Λ(α^-e) = 0
  for (let e = 0; e < n; e++) { const xi = EXP[(255 - e) % 255]; let v = 0; for (let i = C.length - 1; i >= 0; i--) v = mul(v, xi) ^ (C[i] || 0); if (!v) pos.push(e); }
  if (pos.length !== L + f) return null;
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
// Fs: this frame's tiles, one per grid guess; only the one that lines up best with the sum is added.
function combine(acc, Fs) {
  const norm = F => { let rms = 0; for (const v of F) rms += v * v; rms = Math.sqrt(rms / CELLS) || 1; return F.map(v => v / rms); };
  if (!acc.tile) { acc.tile = norm(Fs[0]); acc.frames = 1; acc.miss = 0; return null; }
  let best = -Infinity, bg = null;
  for (const f of Fs.map(norm)) for (let r = 0; r < 4; r++) {
    const G = new Float32Array(CELLS), sg = r & 1 ? -1 : 1;
    for (let b = 0; b < TILE; b++) for (let a = 0; a < TILE; a++) { const [x, y] = MAPS[r](a, b); G[md(y) * TILE + md(x)] = sg * f[b * TILE + a]; }
    for (let dy = 0; dy < TILE; dy++) for (let dx = 0; dx < TILE; dx++) {
      let s = 0; for (let y = 0; y < TILE; y++) for (let x = 0; x < TILE; x++) s += acc.tile[md(y + dy) * TILE + md(x + dx)] * G[y * TILE + x];
      if (s > best) { best = s; bg = { G, dx, dy }; }
    }
  }
  const n = acc.frames, sum = new Float32Array(CELLS);
  if (best / CELLS < 0.08 * n) {                             // matches none of the earlier frames: a bad frame, or the phone moved to another photo
    if (++acc.miss >= 3) { acc.tile = norm(Fs[0]); acc.frames = 1; acc.miss = 0; }   // three in a row: start over
    return null;
  }
  acc.miss = 0;
  for (let y = 0; y < TILE; y++) for (let x = 0; x < TILE; x++) { const k = md(y + bg.dy) * TILE + md(x + bg.dx); sum[k] = acc.tile[k] + bg.G[y * TILE + x]; }
  acc.tile = sum; acc.frames = Math.min(n + 1, 8);
  if (n >= 8) for (let k = 0; k < CELLS; k++) acc.tile[k] *= 7 / 8;   // keep the last ~8 frames
  const r = readTile(acc.tile);
  return r.text ? { ...r, frames: n + 1 } : null;
}

// How many of the least sure bytes to mark as unknown, tried in turn. Each erasure costs half a fixable error, and 12 of the
// 32 extra bytes stay as a check, so a wrong lineup or a photo without a message doesn't turn into a wrong link.
const ERASE = [0, 4, 8, 12, 16, 20];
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
    const code = new Uint8Array(RS_N), rel = new Float32Array(RS_N).fill(Infinity);
    for (let k = 0; k < RS_N * 8; k++) {
      const p = PERM[NSYNC + k], v = t.G[md(((p / TILE) | 0) + t.dy) * TILE + md((p % TILE) + t.dx)];
      if ((v > 0 ? 1 : 0) ^ WHITE[k]) code[k >> 3] |= 128 >> (k & 7);
      rel[k >> 3] = Math.min(rel[k >> 3], Math.abs(v));      // a byte is as sure as its least sure bit
    }
    const weak = [...rel.keys()].sort((i, j) => rel[i] - rel[j]);
    for (const f of ERASE) {                                 // then mark more and more of the least sure bytes as unknown
      const ok = rsDecode(code, weak.slice(0, f));
      if (!ok || ok[0] > MAX_BYTES || ok.subarray(1 + ok[0], RS_K).some(v => v)) continue;   // the hide side pads short messages with zeros
      let fixed = 0; for (let i = 0; i < RS_N; i++) if (ok[i] !== code[i]) fixed++;
      try { return { text: new TextDecoder('utf-8', { fatal: true }).decode(ok.subarray(1, 1 + ok[0])), sync: t.s, rot: t.r, fixedBytes: fixed, erased: f }; } catch { /* not text, keep trying */ }
    }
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

// Shrinks by k >= 1: each new pixel is the area-weighted mean of a k x k square of old ones.
export function shrink(g, W, H, k) {
  const w = Math.floor(W / k), h = Math.floor(H / k), out = new Float32Array(w * h);
  const span = n => Array.from({ length: n }, (_, i) => { const a = i * k, b = a + k, ws = []; for (let j = Math.floor(a); j < Math.ceil(b); j++) ws.push(j, Math.min(b, j + 1) - Math.max(a, j)); return ws; });
  const X = span(w), Y = span(h);
  for (let y = 0; y < h; y++) { const Yy = Y[y]; for (let x = 0; x < w; x++) {
    const Xx = X[x]; let s = 0;
    for (let i = 0; i < Yy.length; i += 2) { const row = Yy[i] * W; let r = 0; for (let j = 0; j < Xx.length; j += 2) r += Xx[j + 1] * g[row + Xx[j]]; s += Yy[i + 1] * r; }
    out[y * w + x] = s / (k * k);
  } }
  return [out, w, h];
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
// No memory across frames: a hand-held phone moves the grid between frames, and averaged spectra smeared the peaks.
export function lattice(g, W, H, S, dbg, quick) {
  const x0 = (W - S) >> 1, y0 = (H - S) >> 1, N = S * S;
  const han = Float64Array.from({ length: S }, (_, i) => 0.5 - 0.5 * Math.cos((2 * Math.PI * i) / S));
  const Cr = new Float64Array(N), Ci = new Float64Array(N);
  let mu = 0; for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) mu += g[(y0 + y) * W + x0 + x]; mu /= N;
  for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) Cr[y * S + x] = (g[(y0 + y) * W + x0 + x] - mu) * han[x] * han[y];
  fft2(Cr, Ci, S);
  const out = [], tilted = [], weak = [];
  let band = 0;
  for (let p0 = 4.5; p0 < 16; p0 *= 1.45, band++) {          // cells of p0 .. 1.45·p0 camera px
    const mask = bandMask(S, p0), re = new Float64Array(N), im = new Float64Array(N);
    for (let i = 0; i < N; i++) { const m = mask[i]; if (m) { re[i] = Cr[i] * m; im[i] = -Ci[i] * m; } }
    fft2(re, im, S);                                         // back to pixels (conjugate trick; only the real part is used)
    const e = new Float32Array(N); let em = 0;
    for (let i = 0; i < N; i++) { e[i] = re[i] * re[i]; em += e[i]; } em /= N;
    const loc = boxMean(e, S, S, 8);
    let mean = 0; for (let i = 0; i < N; i++) { re[i] = e[i] / (loc[i] + em * 0.05); im[i] = 0; mean += re[i]; } mean /= N;
    const R0 = S >= 512 ? Float32Array.from(re) : null;      // kept for the tilt search below
    for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) re[y * S + x] = (re[y * S + x] - mean) * han[x] * han[y];
    fft2(re, im, S);
    let M = new Float32Array(N); for (let i = 0; i < N; i++) M[i] = re[i] * re[i] + im[i] * im[i];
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
    if (R0) weak.push({ R0, p0, band, pk: best ? Math.min(best.p.pk, best.q.pk) : 0 });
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
    if (quick && Math.min(best.p.pk, best.q.pk) >= STRONG) { out.quick = true; break; }   // a clear grid: skip the other size bands (decode looks again if it doesn't read)
    if (dbg) (dbg.bands ??= []).push({ p0: +p0.toFixed(1), top: top.slice(0, 4).map(c => [c.kx, c.ky, +c.pk.toFixed(1)]), pick: [best.p.kx, best.p.ky, best.q.kx, best.q.ky] });
  }
  if (dbg?.forceTilt || !weak.some(w => w.pk >= 6)) for (const w of weak) { const t = tiltLattice(w.R0, S, w.p0, w.band); if (t) tilted.push(t); }
  const all = [...out.sort((p, q) => q.s - p.s), ...tilted.sort((p, q) => q.s - p.s)]; all.quick = out.quick; return all;
}

// Tilted phone: the cell size changes across the frame, which smears the big FFT's peaks. So cut the square into
// 5 x 5 small tiles and, for each guess of the perspective q, map every tile's spectrum back to the centre's
// frequencies and add them up. The right q gives sharp peaks, and with it a perspective map of the whole grid.
// Cell coords c = B x / (1 + q·x) for x in px from the centre, so the local frequency at x is
// f(x) = ((1 + q·x) f0 - q (x·f0)) / (1 + q·x)^2, with f0 the frequency at the centre.
const TT = 128, TOFF = [-192, -96, 0, 96, 192], HANT = Float64Array.from({ length: TT }, (_, i) => 0.5 - 0.5 * Math.cos((2 * Math.PI * i) / TT));
const QSTEP = [2.4e-4, 0.8e-4, 0.3e-4], QMAX = 7.5e-4;   // q up to 7.5e-4/px is about a 45° turn on a phone camera
function tiltLattice(R0, S, p0, band) {
  if (!R0) return null;
  const tiles = [];
  for (const oy of TOFF) for (const ox of TOFF) {
    const x0 = S / 2 + ox - TT / 2, y0 = S / 2 + oy - TT / 2, re = new Float64Array(TT * TT), im = new Float64Array(TT * TT);
    let m = 0; for (let y = 0; y < TT; y++) for (let x = 0; x < TT; x++) m += R0[(y0 + y) * S + x0 + x]; m /= TT * TT;
    for (let y = 0; y < TT; y++) for (let x = 0; x < TT; x++) re[y * TT + x] = (R0[(y0 + y) * S + x0 + x] - m) * HANT[x] * HANT[y];
    fft2(re, im, TT);
    const P = new Float32Array(TT * TT); for (let i = 0; i < P.length; i++) P[i] = re[i] * re[i] + im[i] * im[i];
    let sum = 0; for (let i = 0; i < P.length; i++) sum += Math.sqrt(P[i]);
    const SP = new Float32Array(TT * TT), k = P.length / (sum || 1);  // every tile counts the same, busy or not
    for (let y = 0; y < TT; y++) for (let x = 0; x < TT; x++) SP[(y ^ 64) * TT + (x ^ 64)] = Math.sqrt(P[y * TT + x]) * k;   // centre-shifted: bin k sits at k + 64
    tiles.push({ P: SP, ox, oy });
  }
  const rmin = ((2 * TT) / (p0 * 1.45)) * 0.8, rmax = Math.min(TT / 2 - 3, ((2 * TT) / p0) * 1.07 / 0.7), coarse = [];
  for (let ky = -2; ky <= rmax; ky++) for (let kx = -Math.floor(rmax); kx <= rmax; kx++) { const r = Math.hypot(kx, ky); if (r >= rmin && r <= rmax) coarse.push(kx, ky); }
  const near = pts => { const out = [], seen = new Set(); for (const [cx, cy] of pts) for (let dy = -9; dy <= 9; dy++) for (let dx = -9; dx <= 9; dx++) { const kx = cx + dx, ky = cy + dy, key = ky * 1000 + kx; if (!seen.has(key) && Math.hypot(kx, ky) >= rmin * 0.9) { seen.add(key); out.push(kx, ky); } } return out; };
  const sumAt = (q0, q1, bins) => {                           // the tiles' spectra added up in the centre's frequencies (centre-shifted too)
    const G = new Float32Array(TT * TT), n = bins.length;
    for (const { P, ox, oy } of tiles) {
      const d = 1 + q0 * ox + q1 * oy, id2 = 1 / (d * d);
      for (let i = 0; i < n; i += 2) {
        const kx = bins[i], ky = bins[i + 1], xf = ox * kx + oy * ky, bx = (d * kx - q0 * xf) * id2 + 64, by = (d * ky - q1 * xf) * id2 + 64;
        if (!(bx >= 0 && by >= 0 && bx < TT - 1 && by < TT - 1)) continue;   // past the tile's Nyquist: nothing to add
        const xi = bx | 0, yi = by | 0, fx = bx - xi, fy = by - yi, j = yi * TT + xi;
        G[(ky + 64) * TT + kx + 64] += (P[j] * (1 - fx) + P[j + 1] * fx) * (1 - fy) + (P[j + TT] * (1 - fx) + P[j + TT + 1] * fx) * fy;
      }
    }
    return G;
  };
  const pick = (G, bins, step) => {                           // best square-ish pair of peaks, as in lattice() but allowing for foreshortening
    const at = (kx, ky) => (kx >= -64 && kx < 64 && ky >= -64 && ky < 64 ? G[(ky + 64) * TT + kx + 64] : 0);
    const z = (kx, ky) => { let s1 = 0, s2 = 0, n = 0; for (let dy = -6; dy <= 6; dy += step) for (let dx = -6; dx <= 6; dx += step) if (Math.max(Math.abs(dx), Math.abs(dy)) > 2) { const v = at(kx + dx, ky + dy); if (v) { s1 += v; s2 += v * v; n++; } }
      const m = s1 / n, sd = Math.sqrt(Math.max(1e-12, s2 / n - m * m)); return (at(kx, ky) - m) / sd; };
    const cands = [];
    for (let i = 0; i < bins.length; i += 2) {
      const kx = bins[i], ky = bins[i + 1], v = at(kx, ky); let top = true;
      for (let dy = -step; dy <= step && top; dy += step) for (let dx = -step; dx <= step; dx += step) if ((dx || dy) && at(kx + dx, ky + dy) > v) { top = false; break; }
      if (top) cands.push({ kx, ky, v });
    }
    cands.sort((p, q) => q.v - p.v);
    const top = cands.slice(0, 12).map(c => ({ ...c, pk: z(c.kx, c.ky) }));
    const zNear = (kx, ky) => { let b = -1e9; for (let dy = -step; dy <= step; dy += step) for (let dx = -step; dx <= step; dx += step) { const v = at(kx + dx, ky + dy); if (v && v > b) b = v; } return b > 0 ? b : 0; };
    const dz = (kx, ky) => { if (Math.hypot(kx, ky) > rmax) return 0; let bx = kx, by = ky; for (let dy = -step; dy <= step; dy += step) for (let dx = -step; dx <= step; dx += step) if (at(kx + dx, ky + dy) > at(bx, by)) { bx = kx + dx; by = ky + dy; } return at(bx, by) ? Math.max(0, z(bx, by)) : 0; };
    let best = null;
    for (let i = 0; i < top.length; i++) for (let j = i + 1; j < top.length; j++) {
      const p = top[i], q = top[j], lp = Math.hypot(p.kx, p.ky), lq = Math.hypot(q.kx, q.ky);
      if (Math.abs(p.kx * q.kx + p.ky * q.ky) / (lp * lq) > 0.35 || lp / lq > 1.45 || lq / lp > 1.45) continue;
      // a real grid also shows weaker peaks at p + q and p - q; noise peaks almost never line up like that
      const sc = p.pk + q.pk + 0.5 * (dz(p.kx + q.kx, p.ky + q.ky) + (p.ky - q.ky >= -2 ? dz(p.kx - q.kx, p.ky - q.ky) : dz(q.kx - p.kx, q.ky - p.ky)));
      if (!best || sc > best.s) best = { s: sc, p, q };
    }
    if (best) {                                               // diagonal pair? then the half-sums are the cell axes
      const { p, q } = best, r2 = v => step * Math.round(v / step), peakAt = c => { let bx = c.kx, by = c.ky; for (let dy = -step; dy <= step; dy += step) for (let dx = -step; dx <= step; dx += step) if (at(c.kx + dx, c.ky + dy) > at(bx, by)) { bx = c.kx + dx; by = c.ky + dy; } return { kx: bx, ky: by, pk: z(bx, by) }; };
      const h1 = peakAt({ kx: r2((p.kx + q.kx) / 2), ky: r2((p.ky + q.ky) / 2) }), h2 = peakAt({ kx: r2((p.kx - q.kx) / 2), ky: r2((p.ky - q.ky) / 2) }), lim = 0.4 * Math.min(p.pk, q.pk);
      if (Math.hypot(h1.kx, h1.ky) >= rmin && h1.pk > lim && h2.pk > lim) best = { s: best.s, p: h1, q: h2 };
    }
    return best && { ...best, at };
  };
  let bq = [0, 0], bb = null;
  for (let k = 0; k < QSTEP.length; k++) {                    // coarse to fine search over q: all bins first, then only near the peaks found
    const st = QSTEP[k], c = bq, R = k ? 1 : Math.round(QMAX / st), step = 1;
    const P_ = bb && bb.p, Q_ = bb && bb.q, dm = P_ && (P_.ky - Q_.ky >= -2 ? [P_.kx - Q_.kx, P_.ky - Q_.ky] : [Q_.kx - P_.kx, Q_.ky - P_.ky]);
    const bins = k ? near([[P_.kx, P_.ky], [Q_.kx, Q_.ky], [P_.kx + Q_.kx, P_.ky + Q_.ky], dm, [Math.round((P_.kx + Q_.kx) / 2), Math.round((P_.ky + Q_.ky) / 2)], [Math.round((P_.kx - Q_.kx) / 2), Math.round((P_.ky - Q_.ky) / 2)]]) : coarse;
    if (k) bb = null;
    for (let j = -R; j <= R; j++) for (let i = -R; i <= R; i++) {
      const q0 = c[0] + i * st, q1 = c[1] + j * st; if (Math.hypot(q0, q1) > QMAX * 1.05) continue;
      const b = pick(sumAt(q0, q1, bins), bins, step); if (b && (!bb || b.s > bb.s)) { bb = b; bq = [q0, q1]; }
    }
    if (!bb) return null;
  }
  if (!bb) return null;
  const { at } = bb, refine = ({ kx, ky }) => {
    const v0 = at(kx, ky), dxp = (at(kx - 1, ky) - at(kx + 1, ky)) / (2 * (at(kx - 1, ky) - 2 * v0 + at(kx + 1, ky)) || 1);
    const dyp = (at(kx, ky - 1) - at(kx, ky + 1)) / (2 * (at(kx, ky - 1) - 2 * v0 + at(kx, ky + 1)) || 1);
    return [(kx + Math.max(-0.5, Math.min(0.5, dxp))) / TT, (ky + Math.max(-0.5, Math.min(0.5, dyp))) / TT];
  };
  const f1 = refine(bb.p), f2 = refine(bb.q), det = f1[0] * f2[1] - f1[1] * f2[0];
  if (Math.abs(det) < 1e-6) return null;
  const E1 = [(2 * f2[1]) / det, (-2 * f2[0]) / det]; let E2 = [(-2 * f1[1]) / det, (2 * f1[0]) / det];
  if (E1[0] * E2[1] - E1[1] * E2[0] < 0) E2 = [-E2[0], -E2[1]];
  return { E1, E2, q: bq, pk: [bb.p.pk, bb.q.pk], s: bb.s, band };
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

function inv3(m) {
  const [a, b, c, d, e, f, g, h, i] = m, A = e * i - f * h, B = -(d * i - f * g), C = d * h - e * g, det = a * A + b * B + c * C;
  return [A / det, -(b * i - c * h) / det, (b * f - c * e) / det, B / det, (a * i - c * g) / det, -(a * f - c * d) / det, C / det, -(a * h - b * g) / det, (a * e - b * d) / det];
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
const QMIN = 3.5, STRONG = 8;   // STRONG: peaks this clear (a photo on a screen; paper gives 4-7) take the quick path                                            // live: a grid weaker than this is skipped, so the next frame comes sooner (print peaks are often 4-5)
export function decode(g, W, H, o = {}) {
  if (o.scale > 1) {                                         // read a shrunk copy: the same square then holds more cells, which finds the grid better up close (print)
    const [s, w, h] = shrink(g, W, H, o.scale), r = decode(s, w, h, { ...o, scale: 1 });
    if (r.info?.cell) r.info.cell = +(r.info.cell * o.scale).toFixed(2);   // back to camera px
    return r;
  }
  const big = Math.min(W, H) >= 1024 ? 1024 : Math.min(W, H) >= 512 ? 512 : 256;
  let last = { text: null, info: { stage: 'no ripple found' } }; const Fs = [];
  for (const S of o.S ? [o.S] : [big, 512, 256].filter((v, i, a) => v <= big && a.indexOf(v) === i)) {   // a smaller square copes better with a tilted phone
    let Ls = lattice(g, W, H, S, null, true);
    if (Ls.quick) { const L = Ls[0]; last = readGrid(g, W, H, L, o); if (last.text) return last; Ls = lattice(g, W, H, S); }   // the clear grid didn't read: full search
    const cand = [...Ls.filter(L => !L.q).slice(0, o.tries ?? 2), ...Ls.filter(L => L.q).slice(0, 1)];
    let tried = false;
    for (const L of cand) {
      if (o.acc && Math.min(...L.pk) < QMIN) { if (!tried) last = { text: null, info: { cell: +Math.hypot(...L.E1).toFixed(2), peak: L.pk.map(v => +v.toFixed(1)) } }; continue; }   // live: no clear grid yet, take the next frame sooner
      tried = true;
      last = readGrid(g, W, H, L, o); if (last.text) return last;
      Fs.push(last.F);
    }
  }
  if (o.acc && Fs.length) {                                  // live camera: add this frame's cell readings to the earlier ones
    const r = combine(o.acc, Fs); if (r) return { text: r.text, info: { ...last.info, sync: +r.sync.toFixed(2), fixedBytes: r.fixedBytes, frames: r.frames } };
  }
  return last;
}

const NUDGE = [0.99, 1.01], QNUDGE = [-3e-5, 3e-5], ROUNDS = 2;   // grid nudges in readGrid step 1 (wider or finer sets read no more print frames)
function readGrid(g, W, H, L, o) {
  // A clear grid (a photo on a screen) is searched with 9 samples a cell instead of 25 and may read from the centre
  // tiles alone; a weak one (paper) keeps the careful search, which reads more print frames.
  const { E1, E2 } = L, read = cellReader(g, W, H), clear = Math.min(...L.pk) >= STRONG, fast = clear ? cellReader(g, W, H, 3) : read, cx = W / 2, cy = H / 2, STEP = 8, HALF = 4;
  const patch = (M, a0, b0, r, du, dv) => { let s = 0, n = 0; for (let b = b0 - r; b <= b0 + r; b++) for (let a = a0 - r; a <= a0 + r; a++) { const c = read(M, a + du, b + dv); if (c === c) { s += Math.abs(c); n++; } } return n > (2 * r + 1) ** 2 / 2 ? s / n : NaN; };
  // 1. where the cells start: the offset at which all tiles near the centre agree with each other (photo detail never does)
  let M = [E1[0], E2[0], cx, E1[1], E2[1], cy, 0, 0, 1], bu = 0, bv = 0, bs = -1;
  if (L.q) {                                                 // c = B x / (1 + q·x)  =>  M = move(cx, cy) · inverse([[B, 0], [q, 1]])
    const d = E1[0] * E2[1] - E2[0] * E1[1], B = [E2[1] / d, -E2[0] / d, -E1[1] / d, E1[0] / d], [q0, q1] = L.q;
    const G = [B[0], B[1], 0, B[2], B[3], 0, q0, q1, 1], I = inv3(G);
    M = [I[0] + cx * I[6], I[1] + cx * I[7], I[2] + cx * I[8], I[3] + cy * I[6], I[4] + cy * I[7], I[5] + cy * I[8], I[6], I[7], I[8]];
  }
  const R2 = 24, agree = (u, v, Mx = M) => {
    const F = new Float32Array(CELLS), cnt = new Float32Array(CELLS); let e = 0;
    for (let b = -R2; b <= R2; b++) for (let a = -R2; a <= R2; a++) { const c = fast(Mx, a + u, b + v); if (c === c) { const k = md(b) * TILE + md(a); F[k] += c; cnt[k]++; e += c * c; } }
    let coh = 0; for (let k = 0; k < CELLS; k++) if (cnt[k]) coh += (F[k] * F[k]) / cnt[k];
    return e ? coh / e : 0;
  };
  for (let u = 0; u < 1; u += 1 / 8) for (let v = 0; v < 1; v += 1 / 8) { const s = agree(u, v); if (s > bs) { bs = s; bu = u; bv = v; } }
  const fine = (Mx, u, v, s0) => { let bu = u, bv = v, bs = s0; for (let step = 1 / 32; step > 1 / 100; step /= 2) { const u0 = bu, v0 = bv; for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) { const s = agree(u0 + i * step, v0 + j * step, Mx); if (s > bs) { bs = s; bu = u0 + i * step; bv = v0 + j * step; } } } return [bu, bv, bs]; };
  [bu, bv, bs] = fine(M, bu, bv, bs);
  // The FFT measures a weak print's cell size only to 1-3%, and 1% off already drifts a quarter cell across this area.
  // So also try the size a little bigger and smaller, and keep the one whose tiles agree best.
  const M0start = M, size = (Mx, k) => [Mx[0] * k, Mx[1] * k, Mx[2], Mx[3] * k, Mx[4] * k, Mx[5], Mx[6] * k, Mx[7] * k, Mx[8]];   // M · diag(k, k, 1): cells k times bigger, same centre and tilt
  const tilt = (Mx, d0, d1) => {                             // tilt q changed by (d0, d1) per camera px: M · [[1,0,0],[0,1,0],[-d·E1, -d·E2, 1]]
    const r0 = d0 * E1[0] + d1 * E1[1], r1 = d0 * E2[0] + d1 * E2[1];
    return [Mx[0] - Mx[2] * r0, Mx[1] - Mx[2] * r1, Mx[2], Mx[3] - Mx[5] * r0, Mx[4] - Mx[5] * r1, Mx[5], Mx[6] - Mx[8] * r0, Mx[7] - Mx[8] * r1, Mx[8]];
  };
  // both nudges keep the centre where it is, so the cell phase found above still holds: one score each, refine at the end
  const tryM = Mk => { const s = agree(bu, bv, Mk); if (s > bs) { bs = s; M = Mk; return true; } return false; };
  for (let round = 0; round < ROUNDS; round++) {
    const M0 = M; for (const k of NUDGE) tryM(size(M0, k));
    if (L.q) { const M1 = M; for (const d of QNUDGE) { tryM(tilt(M1, d, 0)) || tryM(tilt(M1, 0, d)); } }
  }
  if (M !== M0start) [bu, bv, bs] = fine(M, bu, bv, bs);
  M = shift(M, bu, bv);
  // 2. follow the grid outwards ring by ring, refitting the map, so a tilted phone stays on the cells.
  //    A patch is matched against the tile read so far (sign and all), so plain background or photo detail can't fool it.
  const T = new Float32Array(CELLS), tn = new Float32Array(CELLS);
  const addPatch = (a0, b0) => { for (let b = b0 - HALF; b < b0 + HALF; b++) for (let a = a0 - HALF; a < a0 + HALF; a++) { const c = read(M, a, b); if (c === c) { const k = md(b) * TILE + md(a); T[k] += c; tn[k]++; } } };
  for (let b = -R2; b < R2; b += STEP) for (let a = -R2; a < R2; a += STEP) addPatch(a + HALF, b + HALF);
  const match = (a0, b0, du, dv) => { let s = 0, n = 0; for (let b = b0 - HALF; b < b0 + HALF; b++) for (let a = a0 - HALF; a < a0 + HALF; a++) { const c = fast(M, a + du, b + dv), k = md(b) * TILE + md(a); if (c === c && tn[k]) { s += c * Math.sign(T[k]); n++; } } return n > 2 * HALF * HALF ? s / n : NaN; };
  const pts = [[0, 0, ...apply(M, 0, 0), 1]], good = new Set(['0,0']), ref = match(0, 0, 0, 0);
  // Wavy paper: one map can't fit the whole print, so every patch keeps where it was really found (seen, camera px).
  // A new patch starts its search from its found neighbours' offset to the map, and in step 3 each patch is read at its own offset.
  const seen = new Map([['0,0', apply(M, 0, 0)]]);
  const offset = (Mi, i, j) => { const [x, y] = seen.get(`${i},${j}`), w = Mi[6] * x + Mi[7] * y + Mi[8]; return [(Mi[0] * x + Mi[1] * y + Mi[2]) / w - i * STEP, (Mi[3] * x + Mi[4] * y + Mi[5]) / w - j * STEP]; };
  for (let ring = 1; ring < 40; ring++) {
    const found = [], Mi = inv3(M);
    for (let j = -ring; j <= ring; j++) for (let i = -ring; i <= ring; i++) {
      if (Math.max(Math.abs(i), Math.abs(j)) !== ring) continue;
      const a0 = i * STEP, b0 = j * STEP;
      let pu = 0, pv = 0, pn = 0;                             // the found neighbours' offset to the map is the best guess for this patch
      for (let q = j - 1; q <= j + 1; q++) for (let p = i - 1; p <= i + 1; p++) if (good.has(`${p},${q}`)) { const [ou, ov] = offset(Mi, p, q); pu += ou; pv += ov; pn++; }
      if (pn) { pu /= pn; pv /= pn; }
      let best = -1, du = 0, dv = 0;
      const R = ring > 2 ? 1 : 2;                             // after two rings the fitted map predicts well, so search less
      for (let p = -R; p <= R; p++) for (let q = -R; q <= R; q++) { const s = match(a0, b0, pu + p / 8, pv + q / 8); if (s > best) { best = s; du = pu + p / 8; dv = pv + q / 8; } }
      if (!(best > 0.3 * ref)) continue;
      { const u0 = du, v0 = dv; for (let p = -1; p <= 1; p++) for (let q = -1; q <= 1; q++) { const s = match(a0, b0, u0 + p / 16, v0 + q / 16); if (s > best) { best = s; du = u0 + p / 16; dv = v0 + q / 16; } } }
      found.push([a0, b0, ...apply(M, a0 + du, b0 + dv), best / ref, i, j]);
    }
    if (!found.length) break;
    for (const f of found) { pts.push(f.slice(0, 5)); good.add(`${f[5]},${f[6]}`); seen.set(`${f[5]},${f[6]}`, [f[2], f[3]]); }
    M = fitMap(pts, ring >= 2 || !!L.q) ?? M;
    for (const f of found) addPatch(f[0], f[1]);
    if (clear && ring === 5) { const r = finish(); if (r.text) return r; }   // about 10 tile copies: enough for a clear photo
  }
  return finish();
  // 3. add up every cell near a patch that followed well
  function finish() {
  const F = new Float32Array(CELLS), cnt = new Float32Array(CELLS);
  let used = 0; const Mi = inv3(M);
  for (const key of good) {
    const [i, j] = key.split(',').map(Number), [ou, ov] = offset(Mi, i, j);
    for (let b = j * STEP - HALF; b < j * STEP + HALF; b++) for (let a = i * STEP - HALF; a < i * STEP + HALF; a++) {
      const c = read(M, a + ou, b + ov); if (c === c) { const k = md(b) * TILE + md(a); F[k] += c; cnt[k]++; used++; }
    }
  }
  for (let k = 0; k < CELLS; k++) F[k] = cnt[k] ? F[k] / cnt[k] : 0;
  const res = readTile(F);
  if (o.dbg) Object.assign(o.dbg, { F, M, patches: good.size, pts });
  return { text: res.text, F, info: { cell: +Math.hypot(...E1).toFixed(2), angle: +((Math.atan2(E1[1], E1[0]) * 180) / Math.PI).toFixed(1), peak: L.pk.map(v => +v.toFixed(1)), patches: good.size, cells: used, sync: +res.sync.toFixed(2), fixedBytes: res.fixedBytes, frames: res.frames ?? 1 } };
  }
}
