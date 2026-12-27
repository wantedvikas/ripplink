"""Local test server for phones on the same Wi-Fi: http on PORT, https on PORT+1 (phones only allow the camera on https).
python3 serve.py [port]   default 8821. Needs openssl.
The certificate is made fresh in a temp folder at every start, so no key is kept on disk.
/phone-url.txt answers with the reader's https address, so the hide page can show it as a QR code."""
import functools, http.server, os, socket, ssl, subprocess, sys, tempfile, threading, time

here = os.path.dirname(os.path.abspath(__file__))
port = int(sys.argv[1]) if len(sys.argv) > 1 else 8821
with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
    s.connect(("192.0.2.1", 9)); ip = s.getsockname()[0]          # sends nothing, only asks which address we use
reader = f"https://{ip}:{port + 1}/read.html"

class Handler(http.server.SimpleHTTPRequestHandler):
    def do_GET(self):
        if self.path.split("?")[0] == "/phone-url.txt":
            body = reader.encode(); self.send_response(200)
            self.send_header("Content-Type", "text/plain"); self.send_header("Content-Length", str(len(body))); self.end_headers()
            self.wfile.write(body); return
        super().do_GET()
    def do_POST(self):                                             # read.html?save=1 sends camera frames here (PNG), saved in _local/frames/ for offline tests
        n = int(self.headers.get("Content-Length", 0))
        if self.path.split("?")[0] != "/frame" or not 0 < n < 30_000_000:
            self.send_error(400); return
        d = os.path.join(here, "_local", "frames", time.strftime("%Y%m%d-%H%M")); os.makedirs(d, exist_ok=True)
        name = os.path.join(d, f"frame-{len(os.listdir(d)) + 1:03d}.png")
        with open(name, "wb") as f: f.write(self.rfile.read(n))
        print("saved", name, flush=True)
        self.send_response(204); self.end_headers()
handler = functools.partial(Handler, directory=here)

ctx = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
with tempfile.TemporaryDirectory() as d:
    subprocess.run(["openssl", "req", "-x509", "-newkey", "rsa:2048", "-nodes", "-days", "30", "-subj", "/CN=ripplink-test",
                    "-addext", f"subjectAltName=IP:{ip},DNS:localhost", "-addext", "extendedKeyUsage=serverAuth",
                    "-keyout", f"{d}/k", "-out", f"{d}/c"], check=True, capture_output=True)
    ctx.load_cert_chain(f"{d}/c", f"{d}/k")

class Secure(http.server.ThreadingHTTPServer):
    def finish_request(self, request, client):                     # handshake in the worker thread, so one bad client can't block others
        request.settimeout(15)
        try: tls = ctx.wrap_socket(request, server_side=True)
        except OSError as e: print(f"https handshake from {client[0]} failed ({e.__class__.__name__}): on the phone, accept the certificate warning", flush=True); return
        with tls: super().finish_request(tls, client)

threading.Thread(target=Secure(("", port + 1), handler).serve_forever, daemon=True).start()
print(f"hide on this computer: http://localhost:{port}   reader on the phone: {reader}", flush=True)
http.server.ThreadingHTTPServer(("", port), handler).serve_forever()
