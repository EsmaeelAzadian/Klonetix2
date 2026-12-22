import http.server, os, random, sys, socketserver
random.seed(int(sys.argv[2]))
ROOT = sys.argv[3]
class H(http.server.BaseHTTPRequestHandler):
    def log_message(self, *a): pass
    def do_GET(self):
        r = random.random()
        if r < 0.25: self.send_response(403); self.end_headers(); self.wfile.write(b"Forbidden"); return
        if r < 0.35: self.close_connection = True; return            # empty reply
        path = os.path.join(ROOT, os.path.basename(self.path))
        data = open(path, "rb").read(); start = 0
        rng = self.headers.get("Range")
        if rng: start = int(rng.split("=")[1].split("-")[0])
        body = data[start:]
        self.send_response(206 if rng else 200)
        self.send_header("Content-Length", str(len(body)))
        if rng: self.send_header("Content-Range", f"bytes {start}-{len(data)-1}/{len(data)}")
        self.end_headers()
        if random.random() < 0.5:                                      # cut off half way
            self.wfile.write(body[: len(body)//3]); self.wfile.flush(); self.close_connection = True; return
        self.wfile.write(body)
class T(socketserver.ThreadingMixIn, http.server.HTTPServer): daemon_threads = True
T(("127.0.0.1", int(sys.argv[1])), H).serve_forever()
