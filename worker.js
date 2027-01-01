// Runs the reader off the main thread so the camera preview stays smooth.
import { decode, luminance } from './core.js?v=9';

// Warm up once at load (the first read is slow while the JS engine compiles), so the first camera frame reads fast.
{ const W = 720, H = 960, g = new Float32Array(W * H); for (let i = 0; i < g.length; i++) g[i] = 128 + 40 * Math.random(); decode(g, W, H, { S: 512, tries: 1 }); }
let acc = {};                                                // running sum of cell readings for the live camera
onmessage = ({ data: { id, buf, W, H, opts } }) => {
  if (opts.reset) acc = {};
  if (opts.live) opts.acc = acc;
  const t0 = performance.now();
  let r;
  try { r = decode(luminance(new Uint8ClampedArray(buf), W, H, 4), W, H, opts); } catch (e) { r = { text: null, info: { error: String(e) } }; }
  postMessage({ id, text: r.text, info: r.info, ms: Math.round(performance.now() - t0) });
};
