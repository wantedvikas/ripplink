// bench.mjs: hide a message in a photo, then read it back through fake camera shots. Needs node + ffmpeg.
// node bench.mjs [strength] [cell px] [tilt | multi]   (tilt: phone turned sideways; multi: weak frames added up)
import { execFileSync } from 'node:child_process';
import * as C from './core.js';

// PHOTO=… MSG=… node bench.mjs  tries another photo or message
const PHOTO = process.env.PHOTO ?? 'samples/vikas.jpg', MSG = process.env.MSG ?? 'https://github.com/wantedvikas/ripplink?src=bench-61-bytes-ok';
const [PW, PH] = execFileSync('ffprobe', ['-v', 'error', '-show_entries', 'stream=width,height', '-of', 'csv=p=0', PHOTO]).toString().trim().split(',').map(Number);
const A = +(process.argv[2] ?? 3), P = +(process.argv[3] ?? 12), W = 1080, H = 2 * Math.round((W * PH) / PW / 2);
const SC = +(process.env.SCALE || 1);   // SCALE=1.5 reads a 1.5x smaller copy of each shot, as the phone does up close
const TMP = `${process.env.TMPDIR || '/tmp/'}bench-shot.jpg`;
const ff = (args, input) => execFileSync('ffmpeg', ['-v', 'error', ...args], { input, maxBuffer: 1e9 });

// 1. Reed–Solomon self-check: up to 16 wrong bytes must come back, 17 must not pass as right
{
  const msg = Uint8Array.from({ length: C.RS_K }, (_, i) => (i * 37 + 11) & 255), code = C.rsEncode(msg);
  for (const k of [0, 1, 8, 16, 17]) {
    const bad = Uint8Array.from(code); const idx = new Set(); while (idx.size < k) idx.add(Math.floor(Math.random() * C.RS_N));
    for (const i of idx) bad[i] ^= 1 + Math.floor(Math.random() * 255);
    const out = C.rsDecode(bad), ok = !!out && out.every((v, i) => v === code[i]);
    if ((k <= 16) !== ok) throw new Error(`RS self-check failed at ${k} errors`);
  }
  for (const [e, f] of [[0, 32], [6, 20], [11, 10], [16, 0], [7, 19], [12, 9]]) {      // e wrong bytes + f marked ones: right when 2e + f <= 32
    const bad = Uint8Array.from(code), idx = [...Array(C.RS_N).keys()].sort(() => Math.random() - 0.5), er = idx.slice(0, f);
    for (const i of idx.slice(0, e + f)) bad[i] ^= 1 + Math.floor(Math.random() * 255);
    const out = C.rsDecode(bad, er), ok = !!out && out.every((v, i) => v === code[i]);
    if ((2 * e + f <= 32) !== ok) throw new Error(`RS erasure self-check failed at ${e} errors + ${f} erasures`);
  }
  console.log('RS self-check ok (16 wrong bytes fixed, 17 refused; with erasures up to 2e + f = 32)');
}
// shrink self-check: a flat image stays flat, pairs average at k 2, and at k 1.5 nothing is lost or counted twice
{
  const W = 9, H = 6, flat = new Float32Array(W * H).fill(7), ramp = Float32Array.from({ length: W * H }, (_, i) => i % W);
  const [f] = C.shrink(flat, W, H, 1.5), [r2, w2] = C.shrink(ramp, W, H, 2), [r15] = C.shrink(ramp, W, H, 1.5);
  const sum = a => a.reduce((p, v) => p + v, 0);
  if (f.some(v => Math.abs(v - 7) > 1e-5) || r2.some((v, i) => Math.abs(v - (2 * (i % w2) + 0.5)) > 1e-5) || Math.abs(sum(r15) * 2.25 - sum(ramp)) > 1e-3) throw new Error('shrink self-check failed');
  console.log('shrink self-check ok');
}

// 2. hide
const src = ff(['-i', PHOTO, '-vf', `scale=${W}:${H}`, '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-']);
const enc = C.embed(src, W, H, MSG, { ch: 3, strength: A, P });
let se = 0; for (let i = 0; i < src.length; i++) se += (enc[i] - src[i]) ** 2;
console.log(`hidden ${new TextEncoder().encode(MSG).length} bytes, strength ${A}, cell ${P}px, PSNR ${(10 * Math.log10((255 * 255) / (se / src.length))).toFixed(1)} dB`);
ff(['-y', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', `${W}x${H}`, '-i', '-', 'hidden.png'], Buffer.from(enc));

// 3. fake camera: perspective, blur, exposure, noise, optional JPEG
// tilt: the phone turned sideways by that many degrees, seen through a pinhole camera of focal length f px
// (f 1400 is about an iPhone main camera filming 1080 px wide in portrait); s is the scale at the centre.
function shot(img, { s = 0.8, rot = 0, px = 0, py = 0, tilt = 0, f = 1400, blur = 1, noise = 3, gain = 0.85, off = 14, jpeg = 0, CW = 1080, CH = 1920 }) {
  const th = (rot * Math.PI) / 180, co = Math.cos(th), si = Math.sin(th), out = new Float32Array(CW * CH * 3);
  const ct = Math.cos((tilt * Math.PI) / 180), st = Math.sin((tilt * Math.PI) / 180), Z = f / s;
  for (let y = 0; y < CH; y++) for (let x = 0; x < CW; x++) {
    const dx = x - CW / 2, dy = y - CH / 2, o = (y * CW + x) * 3;
    let u, v;
    if (tilt) {                                                    // ray through the pixel meets the turned screen
      const rx = co * dx + si * dy, ry = -si * dx + co * dy, den = f * ct - rx * st;
      if (den <= 0) { out[o] = 22; out[o + 1] = 22; out[o + 2] = 26; continue; }
      const uu = (rx * Z) / den; u = uu + W / 2; v = (ry * (Z + uu * st)) / f + H / 2;
    } else {                                                       // solve (sR - d pᵀ)(u,v) = d
      const a = s * co - dx * px, b = -s * si - dx * py, c = s * si - dy * px, d = s * co - dy * py, det = a * d - b * c;
      u = (d * dx - b * dy) / det + W / 2; v = (-c * dx + a * dy) / det + H / 2;
    }
    if (u < 0 || v < 0 || u >= W - 1 || v >= H - 1) { out[o] = 22; out[o + 1] = 22; out[o + 2] = 26; continue; }
    const ui = u | 0, vi = v | 0, fu = u - ui, fv = v - vi;
    for (let k = 0; k < 3; k++) { const j = (vi * W + ui) * 3 + k; out[o + k] = (img[j] * (1 - fu) + img[j + 3] * fu) * (1 - fv) + (img[j + W * 3] * (1 - fu) + img[j + W * 3 + 3] * fu) * fv; }
  }
  if (blur > 0) {                                                  // separable gaussian
    const r = Math.ceil(blur * 3), kern = Array.from({ length: 2 * r + 1 }, (_, i) => Math.exp(-((i - r) ** 2) / (2 * blur * blur))), ks = kern.reduce((p, q) => p + q);
    const tmp = new Float32Array(out.length);
    for (let y = 0; y < CH; y++) for (let x = 0; x < CW; x++) for (let k = 0; k < 3; k++) { let acc = 0; for (let i = -r; i <= r; i++) acc += kern[i + r] * out[(y * CW + Math.min(CW - 1, Math.max(0, x + i))) * 3 + k]; tmp[(y * CW + x) * 3 + k] = acc / ks; }
    for (let y = 0; y < CH; y++) for (let x = 0; x < CW; x++) for (let k = 0; k < 3; k++) { let acc = 0; for (let i = -r; i <= r; i++) acc += kern[i + r] * tmp[(Math.min(CH - 1, Math.max(0, y + i)) * CW + x) * 3 + k]; out[(y * CW + x) * 3 + k] = acc / ks; }
  }
  let bytes = new Uint8ClampedArray(out.length);
  for (let i = 0; i < out.length; i++) { const n = Math.sqrt(-2 * Math.log(Math.random() + 1e-12)) * Math.cos(2 * Math.PI * Math.random()); bytes[i] = gain * out[i] + off + noise * n; }
  if (jpeg) { ff(['-y', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', `${CW}x${CH}`, '-i', '-', '-q:v', String(jpeg), TMP], Buffer.from(bytes));
    bytes = new Uint8ClampedArray(ff(['-i', TMP, '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-'])); }
  return { bytes, CW, CH };
}

if (process.argv[4] === 'tilt') {                         // phone turned sideways: 4 holds per angle, each up to 8 shaky frames in live mode, plus the full decoder on one shot
  let ms = 0, n = 0;
  for (const tilt of [0, 10, 20, 30, 40]) {
    let full = 0; const at = [];
    for (let k = 0; k < 4; k++) {
      const acc = {}, t = k % 2 ? -tilt : tilt, rot = 2 + k * 23; let got = 0;
      for (let f = 1; f <= 8 && !got; f++) {
        const { bytes, CW, CH } = shot(enc, { s: 0.8 + 0.003 * Math.sin(f + k), tilt: t + 0.3 * Math.sin(f * 1.3), rot: rot + 0.1 * Math.sin(f * 1.7), blur: 1, noise: 3 });
        const g = C.luminance(bytes, CW, CH, 3), t0 = Date.now(), r = C.decode(g, CW, CH, { scale: SC, S: 512, tries: 2, acc }); ms += Date.now() - t0; n++;
        if (r.text === MSG) got = f;
        if (f === 1) full += C.decode(g, CW, CH, { scale: SC }).text === MSG;
      }
      at.push(got || '-');
    }
    console.log(`tilt ${String(tilt).padStart(2)}°: live read at frame [${at}] (- = not in 8), full decoder ${full}/4`);
  }
  console.log(`live: ${Math.round(ms / n)} ms a frame`);
  process.exit(0);
}
if (process.argv[4] === 'multi') {                        // live-camera mode: weak frames one after another, shared running sums, 6 runs each
  for (const noise of [5, 7]) {
    let alone = 0, frames = 0, reads = [];
    for (let run = 0; run < 6; run++) {
      const acc = {}; let at = 0;
      for (let k = 1; k <= 8 && !at; k++) {
        const { bytes, CW, CH } = shot(enc, { s: 0.8 + 0.002 * Math.sin(k + run), rot: 2 + 0.08 * Math.sin(k * 1.7 + run), blur: 1.3, noise, gain: 0.7, off: 20 });
        const g = C.luminance(bytes, CW, CH, 3);
        if (C.decode(g, CW, CH, { scale: SC, S: 512, tries: 2 }).text === MSG) alone++;
        frames++;
        if (C.decode(g, CW, CH, { scale: SC, S: 512, tries: 2, acc }).text === MSG) at = k;
      }
      reads.push(at || '-');
    }
    console.log(`noise ${noise}: single frames read ${alone}/${frames}; live mode read at frame [${reads}] (- = not in 8)`);
  }
  process.exit(0);
}
const cases = [
  { name: 'clean, straight', s: 0.9, blur: 0.6, noise: 1.5 },
  { name: 'normal hold', s: 0.8, rot: 4, blur: 1, noise: 3 },
  { name: 'farther', s: 0.65, rot: -6, blur: 1, noise: 3 },
  { name: 'sideways phone', s: 0.75, rot: 92, blur: 1, noise: 3 },
  { name: 'upside down', s: 0.8, rot: 181, blur: 1, noise: 3 },
  { name: 'tilted a bit', s: 0.8, rot: 3, px: 0.00004, py: 0.00003, blur: 1, noise: 3 },
  { name: 'tilted a lot', s: 0.8, rot: 3, px: 0.00012, blur: 1, noise: 3 },
  { name: 'soft focus', s: 0.8, rot: 2, blur: 1.6, noise: 3 },
  { name: 'phone photo jpeg', s: 0.8, rot: 5, blur: 1, noise: 4, jpeg: 3 },
  { name: 'heavy jpeg', s: 0.8, rot: 5, blur: 1, noise: 5, jpeg: 8 },
];
let pass = 0;
for (const cs of cases) {
  const { bytes, CW, CH } = shot(enc, cs), t0 = Date.now(), r = C.decode(C.luminance(bytes, CW, CH, 3), CW, CH, { scale: SC });
  const ok = r.text === MSG; pass += ok;
  console.log(`${ok ? 'PASS' : 'FAIL'}  ${cs.name.padEnd(16)} ${Date.now() - t0} ms  ${JSON.stringify(r.info)}`);
  if (cs.name === 'normal hold') ff(['-y', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', `${CW}x${CH}`, '-i', '-', 'shot.png'], Buffer.from(bytes));
}
const plain = shot(src, cases[1]), rp = C.decode(C.luminance(plain.bytes, plain.CW, plain.CH, 3), plain.CW, plain.CH, { scale: SC });
console.log(`${pass}/${cases.length} read right; photo without message reads: ${JSON.stringify(rp.text)} (must be null)`);
