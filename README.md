<p align="center"><img src="docs/logo.svg" width="96" alt="Ripplink logo"></p>

<h1 align="center">Ripplink</h1>

<p align="center"><b>Hide a link inside a photo. The photo looks the same. A phone camera reads the link back.</b></p>

<p align="center">
  <a href="https://x.com/vikasfrontend"><img src="https://img.shields.io/badge/@vikasfrontend-000000?style=flat-square&logo=x&logoColor=white" alt="Vikas Ghodke on X"></a>
  <a href="https://wantedvikas.github.io/ripplink/"><img src="https://img.shields.io/badge/live%20demo-try%20it-7EE0A1?style=flat-square" alt="Live demo"></a>
</p>

<p align="center"><img src="docs/hero.png" width="800" alt="The same photo three times: the original, the photo with a link hidden inside, and the hidden ripple made 12 times louder"></p>

A QR code is ugly. You have to stick a black-and-white square on your poster, your slide or your photo.
Ripplink hides the link inside the photo itself, as a faint ripple your eye doesn't notice.
Point a phone camera at the photo and the link pops up, ready to open.

- **No app.** The reader is a web page. It runs in Safari or Chrome on the phone.
- **No AI model.** No neural network, no training, no weights to download. It's plain signal processing: an FFT, a grid tracker and Reed–Solomon error correction, in one 28 KB JavaScript file (10 KB gzipped).
- **No server.** The photo never leaves your device. Hiding and reading both happen in the browser.
- **Up to 61 bytes.** That's a full link like `https://github.com/wantedvikas/ripplink?from=poster`, or a short note.

## Try it

1. Open the **[live demo](https://wantedvikas.github.io/ripplink/)** on a laptop. It already has a sample photo with a link inside.
2. Click **Show big for the phone**, so the photo fills the screen.
3. Scan the QR code next to it with your phone (or open `https://wantedvikas.github.io/ripplink/read.html`), tap **Start camera**, and point it at the photo.
4. The link shows up. Tap **Open**.

To hide your own message: **Use another photo**, type the message, **Hide message**, then **Download PNG** or **Show big for the phone**.

Save the result as PNG. A heavy JPEG (like WhatsApp's) wipes most of the ripple out.

## How it works

### Hiding

The photo is scaled to 1080 px wide and cut into small square cells, 12 × 12 px each.
Every cell carries one bit as a plaid ripple, `±sin(2πs)·sin(2πt)` across the cell, added to red, green and blue alike:

- **Busy areas get a stronger ripple** (up to 2× strength), flat areas a gentler one (0.4×), because the eye hides changes in texture better than in a clear sky.
- **The photo's own pattern is cancelled out.** Before adding the ripple, the hider measures how much the photo itself already looks like the ripple in that cell and adds just enough to win (at most 2.5×). This is called informed embedding.

The bits are laid out in a **tile of 28 × 28 = 784 cells**:

| Part | Cells | What it does |
|---|---|---|
| Sync | 32 | A fixed pattern that tells the reader how the tile is turned and where it starts |
| Data | 752 | 94 bytes = 1 length byte + 61 message bytes + 32 Reed–Solomon parity bytes |

The cells are spread over the tile in a fixed random order, and the bits are XORed with a fixed random stream, so no visible structure shows up.
The tile repeats across the whole photo: a 1080 × 1920 photo holds about 18 copies. The reader adds them all up, which is why a blurry, noisy camera frame still works.

Reed–Solomon over GF(256) fixes up to **16 wrong bytes out of 94**.

### Reading

Every camera frame goes through these steps in a Web Worker:

1. **Find the grid.** Take the middle 512 × 512 px, run an FFT, and keep a ring of frequencies around the cell size. Squaring that signal turns the plaid into a clean lattice of peaks, whatever bits it carries. A second FFT finds the two strongest peaks at 90° to each other. They give the cell size and the angle. Each pixel is first divided by its local energy, so the photo's own edges can't drown the ripple out.
2. **Find where the cells start.** Try 8 × 8 sub-cell offsets and keep the one where all the tiles agree with each other (photo detail never does), then refine it to 1/64 of a cell.
3. **Follow the grid outwards**, ring by ring, matching each patch against the tile read so far. After each ring it refits a perspective map (a homography), so a tilted phone stays on the cells.
4. **Fold** every cell into one 28 × 28 tile.
5. **Decode.** Try the 4 rotations × 784 shifts, sort them by how well the sync cells match, and run Reed–Solomon on the best ones. A wrong guess fails the check, so a photo without a message reads as nothing.

On a live camera, the reader also averages the spectrum over recent frames and adds up the cell readings across frames. Two workers take turns on frames.

## Numbers

All measured, not estimated.

**Bench** (`node bench.mjs`): the sample selfie with a 61-byte link, through 10 fake camera shots (scale, rotation, perspective, blur, noise, gain, JPEG).
PSNR 39.6 dB. 8 of 10 read right:

| Shot | Result |
|---|---|
| Clean, straight | ✅ |
| Normal hold (slight turn, blur, noise) | ✅ |
| Farther away | ✅ |
| Phone held sideways | ✅ |
| Upside down | ✅ |
| Tilted a bit | ✅ |
| Tilted a lot (about ±6% scale across the photo) | ❌ |
| Soft focus | ✅ |
| Phone-quality JPEG | ✅ |
| Heavy JPEG + noise (WhatsApp-like) | ❌ |

The plain photo without a message reads as nothing, as it should.

**Real phone.** iPhone with Safari, pointed at the sample selfie on a Mac screen:

| Setup | Time to read |
|---|---|
| Photo shown big | **0.8 s** (3 tries) |
| Photo shown big, another run | 4 s (5 tries) |
| Photo shown small in a browser window | 8.7 s (66 tries) |

One try takes about 165–240 ms on a Mac (Chrome or Node). Hiding takes about 70 ms.

**Other photos** (bench, strength 3 unless noted):

| Photo | PSNR | Read right |
|---|---|---|
| Sample selfie, outdoors | 39.6 dB | 8 / 10 |
| Bright 3D render | 42.8 dB | 9 / 10 |
| Flat-lay on grey | 41.2 dB | 8 / 10 |
| Dark close-up full of detail, strength 3 | 38.8 dB | 3 / 10 |
| Same, strength 5 | 35.3 dB | 7 / 10 |

## Limits

- **61 bytes.** Hindi and other non-Latin text works (UTF-8), but each Devanagari letter takes 3 bytes, so about 18 letters fit.
- **Heavy JPEG breaks it.** Share the PNG, or show the photo on a screen.
- **Dark, busy photos need more strength** (Settings → Strength 4–5), which adds a faint grain.
- **Fill the camera view.** A photo that's small on the screen takes longer, as the table shows.
- **Tested on screens only.** Printed paper hasn't been tested yet.
- **Not a security feature.** Anyone with the reader can read the message. It's a hidden link, not a secret.

## Has this been done before?

The idea, yes. This exact thing, as far as I could find, no.

- **[StegaStamp](https://arxiv.org/abs/1904.05343)** (Tancik, Mildenhall and Ng, CVPR 2020) hides hyperlinks in printed photos and reads them with a camera. It uses trained neural networks for hiding, finding and reading, and carries 100 bits, which is 56 bits after error correction (about 7 characters, [code](https://github.com/tancik/StegaStamp)). It is built to survive printing and real-world light, which Ripplink hasn't been tested on.
- **[Digimarc Barcode](https://barcodeguide.seagullscientific.com/Content/DigimarcBarcode.htm)** is a commercial invisible watermark printed across product packaging. Phones read it with the Digimarc app. It carries product codes, not your own link.
- **[TrustMark](https://opensource.contentauthenticity.org/docs/sdk-repos/trustmark/js/)** (Content Authenticity Initiative) is an open-source neural watermark. Its JavaScript version only reads; hiding needs Python.

What Ripplink adds: hiding and reading both run in a plain browser, there's no neural network, a full 61-byte link fits, and a phone camera reads it from a screen in about a second.

## Run it locally

```bash
git clone https://github.com/wantedvikas/ripplink
cd ripplink
python3 serve.py
```

Open `http://localhost:8821` on your computer. The page shows a QR code with the reader's https address on your Wi-Fi (phones only allow the camera on https). On the phone, accept the self-signed certificate warning once.

Bench (needs Node and ffmpeg):

```bash
node bench.mjs                  # sample photo, strength 3, cell 12 px
node bench.mjs 4 12             # strength 4
PHOTO=my.jpg MSG="hello" node bench.mjs
node bench.mjs 3 12 multi       # live-camera mode: weak frames added up
```

## Files

| File | What it is |
|---|---|
| `core.js` | Everything: hiding (`embed`), reading (`decode`), Reed–Solomon, the tile layout. No dependencies. |
| `worker.js` | Runs `decode` off the main thread |
| `index.html` | Hide a message in a photo |
| `read.html` | The phone camera reader |
| `bench.mjs` | Fake camera shots for testing |
| `serve.py` | Local http + https server for testing on a phone |
| `samples/vikas.jpg` | Sample photo (photo details such as location removed) |
| `docs/make-hero.html` | Draws `docs/hero.png` |

The QR code on the hide page uses the [qrcode](https://www.npmjs.com/package/qrcode) package from a CDN. `core.js` and the reader have no dependencies.

## License

MIT © Vikas Ghodke. Made by [@vikasfrontend](https://x.com/vikasfrontend).
