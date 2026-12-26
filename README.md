<p align="center"><img src="docs/logo.svg" width="96" alt="Ripplink logo"></p>

<h1 align="center">Ripplink</h1>

<p align="center"><b>Hide a link inside a photo. The photo looks the same. A phone camera reads the link back.</b></p>

<p align="center">
  <a href="https://x.com/vikasfrontend"><img src="https://img.shields.io/badge/@vikasfrontend-000000?style=flat-square&logo=x&logoColor=white" alt="Vikas Ghodke on X"></a>
  <a href="https://wantedvikas.github.io/ripplink/"><img src="https://img.shields.io/badge/live%20demo-try%20it-7EE0A1?style=flat-square" alt="Live demo"></a>
  <a href="https://doi.org/10.5281/zenodo.25654826"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25654826.svg" alt="Paper DOI 10.5281/zenodo.25654826"></a>
</p>

<p align="center"><img src="docs/hero.png" width="800" alt="The same photo three times: the original, the photo with a link hidden inside, and the hidden ripple made 12 times louder"></p>

A QR code is ugly. You have to stick a black-and-white square on your poster, your slide or your photo.
Ripplink hides the link inside the photo itself, as a faint ripple your eye doesn't notice.
Point a phone camera at the photo and the link pops up, ready to open.

- **No app.** The reader is a web page. It runs in Safari or Chrome on the phone.
- **No AI model.** No neural network, no training, no weights to download. It's plain signal processing: an FFT, a grid tracker and Reed–Solomon error correction, in one 38 KB JavaScript file (13 KB gzipped).
- **No server.** The photo never leaves your device. Hiding and reading both happen in the browser.
- **Up to 61 bytes.** That's a full link like `https://github.com/wantedvikas/ripplink?from=poster`, or a short note.

[Why it's different](#why-ripplink-is-different) · [Can it replace a QR code?](#can-it-replace-a-qr-code) · [Paper](https://doi.org/10.5281/zenodo.25654826)

## Try it

1. Open the **[live demo](https://wantedvikas.github.io/ripplink/)** on a laptop. It already has a sample photo with a link inside.
2. Click **Show big for the phone**, so the photo fills the screen.
3. Scan the QR code next to it with your phone (or open `https://wantedvikas.github.io/ripplink/read.html`), tap **Start camera**, and point it at the photo.
4. The link shows up. Tap **Open**.

To hide your own message: **Use another photo**, type the message, **Hide message**, then **Download PNG** or **Show big for the phone**.

Save the result as PNG. In one test the photo still read after it was sent on WhatsApp as a normal photo, but a heavy JPEG can wipe the ripple out. To print it, set **Settings → Strength 5** first.

### UPI payment links

A photo can also carry a UPI payment link, so scanning it opens a UPI app to pay.

1. On the hide page, open **UPI payment link**, then type the UPI ID, a name and an amount (name and amount are optional).
2. Click **Put it in the message**, then **Hide message**.

The page writes a standard link like `upi://pay?pa=name@okaxis&pn=Shop&am=50`, and the reader adds `&cu=INR`. When the reader finds one, it shows **Pay ₹50 to Shop** and the UPI ID first, then the buttons:

- **iPhone:** iOS has no app picker for UPI links, so there is one button each for Google Pay, PhonePe and Paytm. All three opened with the payee and amount filled in on an iPhone 15 with Safari.
- **Android:** one **Pay with a UPI app** button, which opens the phone's UPI app picker. Not tested on a real Android phone yet.

No money moves until the payer checks the name in their UPI app and enters their PIN there. Ripplink never sees the payment.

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
   If the phone is turned, the cells are bigger on one side than the other and the peaks smear. Then the reader also cuts the square into 25 small tiles, and tries perspectives until their spectra line up into sharp peaks again. That gives a perspective map to start from.
2. **Find where the cells start.** Try 8 × 8 sub-cell offsets and keep the one where all the tiles agree with each other (photo detail never does), then refine it to 1/64 of a cell.
3. **Follow the grid outwards**, ring by ring, matching each patch against the tile read so far. After each ring it refits a perspective map (a homography), so a tilted phone stays on the cells.
4. **Fold** every cell into one 28 × 28 tile.
5. **Decode.** Try the 4 rotations × 784 shifts, sort them by how well the sync cells match, and run Reed–Solomon on the best ones. A wrong guess fails the check, so a photo without a message reads as nothing.

On a live camera, the reader also averages the spectrum over recent frames and adds up the cell readings across frames. Two workers take turns on frames.

## Numbers

All measured, not estimated.

**Bench** (`node bench.mjs`): the sample selfie with a 61-byte link, through 10 fake camera shots (scale, rotation, perspective, blur, noise, gain, JPEG).
PSNR 39.6 dB. 9 of 10 read right:

| Shot | Result |
|---|---|
| Clean, straight | ✅ |
| Normal hold (slight turn, blur, noise) | ✅ |
| Farther away | ✅ |
| Phone held sideways | ✅ |
| Upside down | ✅ |
| Tilted a bit | ✅ |
| Tilted a lot (about ±6% scale across the photo) | ✅ |
| Soft focus | ✅ |
| Phone-quality JPEG | ✅ |
| Heavy JPEG + noise | ❌ |

The plain photo without a message reads as nothing, as it should.

**Real WhatsApp.** The sample photo sent on WhatsApp as a normal photo, then shown on a Mac screen: the iPhone read the link in 5.6 s with 0 of 94 bytes to fix (one test).

**Print, first test.** The sample photo made at Strength 5, printed on paper and read with an iPhone 15 (`read.html?trials=10`): 4 of 10 reads, median 8.0 s, slowest 10.2 s, with 1–11 of 94 bytes fixed by Reed–Solomon. The same photo at the default strength didn't read from paper. Print works only some of the time so far.

**Phone turned** (`node bench.mjs 3 12 tilt`): the screen turned sideways in front of a simulated phone camera, 4 holds per angle.

| Turn | Read on the first frame | Live camera, within 8 frames |
|---|---|---|
| 0° | 4 / 4 | 4 / 4 |
| 10° | 4 / 4 | 3 / 4 |
| 20° | 3 / 4 | 3 / 4 |
| 30° | 4 / 4 | 3 / 4 |
| 40° | 4 / 4 | 3 / 4 |

Before the perspective search, the same test read 1 of 16 turned shots on the first frame.

**Real phone.** iPhone 15 with Safari, pointed at the sample selfie on a 24-inch monitor, 10 reads in a row per setup (`read.html?trials=10`):

| Setup | Read | Typical re-read |
|---|---|---|
| Photo shown big, about 40 cm | 10 / 10 | 0.4 s |
| Phone turned about 20° sideways | 10 / 10 | 0.8 s |
| Phone turned about 30° sideways | 10 / 10 | 0.8 s |
| Phone tilted about 30° up or down | 10 / 10 | 0.8 s |

Before the perspective search, the 30° setup read 0 of 10. With that earlier reader, straight-on setups at 25 cm, 70 cm, normal page size and half brightness all read 10 of 10.

One try takes about 160–240 ms on a Mac mini M1 (Node) with the phone straight, and about 350 ms when it's turned and the perspective search runs. Hiding a link in a 1080 × 1440 photo takes about 120–160 ms.

**Other photos** (bench, strength 3 unless noted):

| Photo | PSNR | Read right |
|---|---|---|
| Sample selfie, outdoors | 39.6 dB | 9 / 10 |
| Bright 3D render | 42.9 dB | 9 / 10 |
| Flat-lay on grey | 41.3 dB | 9 / 10 |
| Dark close-up full of detail, strength 3 | 38.8 dB | 4 / 10 |
| Same, strength 5 | 35.3 dB | 9 / 10 |

## Limits

- **61 bytes.** Hindi and other non-Latin text works (UTF-8), but each Devanagari letter takes 3 bytes, so about 18 letters fit.
- **Heavy JPEG breaks it.** Share the PNG, or show the photo on a screen.
- **Dark, busy photos need more strength** (Settings → Strength 4–5), which adds a faint grain.
- **Fill the camera view.** A photo that's small on the screen takes longer.
- **A turned phone is slower.** It reads, but often takes a few frames more than straight on. Turns past about 40° haven't been tested.
- **Print is weak so far.** The first print test read 4 of 10 times at Strength 5, in about 8 s. Screens work much better.
- **Not a security feature.** Anyone with the reader can read the message. It's a hidden link, not a secret.
- **Check who you pay.** Anyone can hide their own UPI link in a photo, the same as with a printed UPI QR. Before you enter your PIN, check the name your UPI app shows.

## Has this been done before?

The idea, yes. This exact thing, as far as I could find, no.

- **[StegaStamp](https://arxiv.org/abs/1904.05343)** (Tancik, Mildenhall and Ng, CVPR 2020) hides hyperlinks in printed photos and reads them with a camera. It uses trained neural networks for hiding, finding and reading, and carries 100 bits, which is 56 bits after error correction (about 7 characters, [code](https://github.com/tancik/StegaStamp)). It is built to survive printing and real-world light, which Ripplink hasn't been tested on.
- **[Digimarc Barcode](https://barcodeguide.seagullscientific.com/Content/DigimarcBarcode.htm)** is a commercial invisible watermark printed across product packaging. Phones read it with the Digimarc app. It carries product codes, not your own link.
- **[TrustMark](https://opensource.contentauthenticity.org/docs/sdk-repos/trustmark/js/)** (Adobe, Content Authenticity Initiative) is an open-source neural watermark with 100 raw bits, 40–75 of them data depending on the error-correction mode ([config](https://opensource.contentauthenticity.org/docs/trustmark/python/CONFIG)). Its JavaScript version only reads; hiding needs Python or Rust.

## Why Ripplink is different

| | QR code | StegaStamp | Digimarc | TrustMark | **Ripplink** |
|---|---|---|---|---|---|
| Can you see it? | Yes, a black-and-white square | No | No | No | **No** |
| How it works | Printed pattern | Trained neural networks | Commercial, closed | Trained neural networks | **Plain signal processing, no neural network** |
| What it carries | Up to 2,953 bytes | 56 bits after error correction (about 7 characters) | Product codes | 40–75 bits after error correction | **61 bytes (488 bits), a full link** |
| Hide a message | Any QR generator | Python | Digimarc's own tools | Python or Rust | **In the browser** |
| Read it | Any camera app | Python | Digimarc app | Browser (read only) | **In the browser** |
| Install anything? | No | Yes | Yes | Yes, to hide | **No** |
| Open source | The standard is open | Yes | No | Yes | **Yes, MIT** |

What that means in practice:

1. **No AI model.** StegaStamp and TrustMark need a trained network (and the weights to download). Ripplink is an FFT, a grid tracker and Reed–Solomon, in one 38 KB file. You can read every line of it, and it runs on any phone browser.
2. **A full link fits.** 61 bytes holds a real URL like `https://github.com/wantedvikas/ripplink?from=poster`. StegaStamp holds about 7 characters, so a link has to be a short ID that a server looks up.
3. **Nothing to install, both ways.** Hiding and reading are two web pages. The photo never leaves your device.
4. **Fast.** An iPhone read it from a screen in 0.8 s in our test.
5. **Honest about where it stops.** StegaStamp is built and tested for printed photos in real-world light. Ripplink is tested on screens, and its first print test read only 4 of 10 times. See [Limits](#limits).

## Can it replace a QR code?

In some places, yes, today. In others, not yet.

A QR code works because every camera knows how to read it. But it costs you a black square in the middle of your design, and it says "scan me" louder than the picture itself. Ripplink hides the link inside the picture, so the picture stays clean, and there's no corner or marker to find: the message repeats about 18 times across a 1080 × 1920 photo, and the reader adds up whatever it sees.

**Where it can replace a QR code now:**

- **Photos on a screen.** A product photo on a shop's TV, a slide in a talk, a photo on a laptop or tablet. Show it, and anyone with the reader page open gets the link.
- **Images you share as PNG.** A wedding invite photo with the RSVP link inside, a portfolio photo with your site inside, a menu photo with the order page inside.
- **Anywhere a QR square would spoil the picture.** Thumbnails, digital posters, art, profile photos.

**Where QR still wins:**

- **Camera apps read QR codes on their own.** For Ripplink you first open the reader page. If a camera app or a browser built the reader in, it would work like QR, but that's not the case today.
- **Print and distance.** QR works on paper and from far away. Ripplink's first print test read 4 of 10 times.
- **Heavy compression.** QR survives almost any compression. Ripplink read a WhatsApp photo in one test, but a heavy JPEG can break it, so share the PNG when you can.
- **More data.** QR holds up to 2,953 bytes. Ripplink holds 61.

So Ripplink isn't a drop-in QR killer yet. It's a step towards photos that carry their own link without showing a square, in a form anyone can run and check.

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
node bench.mjs 3 12 tilt        # phone turned 0–40°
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

## Paper

The method, the bench and the phone tests are written up in a preprint on Zenodo: [doi.org/10.5281/zenodo.25654826](https://doi.org/10.5281/zenodo.25654826).

```bibtex
@misc{ghodke2026ripplink,
  author    = {Ghodke, Vikas},
  title     = {Ripplink: Camera-Readable Hidden Links in Photographs with Classical Signal Processing in the Browser},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25654826}
}
```

## License

MIT © Vikas Ghodke. Made by [@vikasfrontend](https://x.com/vikasfrontend).
