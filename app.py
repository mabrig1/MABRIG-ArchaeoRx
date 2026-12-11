from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import json, os, argparse
from engine import chronology, morphometry, spatial
ROOT=Path(__file__).resolve().parent
class Handler(BaseHTTPRequestHandler):
    def reply(self,data,content='application/json',status=200):
        if not isinstance(data,bytes): data=json.dumps(data,allow_nan=False).encode()
        self.send_response(status);self.send_header('Content-Type',content);self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.end_headers();self.wfile.write(data)
    def do_GET(self):
        if self.path=='/':return self.reply((ROOT/'templates/index.html').read_bytes(),'text/html; charset=utf-8')
        if self.path=='/api/evidence':return self.reply(chronology((ROOT/'data/evidence.csv').read_text()))
        if self.path=='/data/evidence.csv':return self.reply((ROOT/'data/evidence.csv').read_bytes(),'text/csv; charset=utf-8')
        self.reply({'error':'Not found'},status=404)
    def do_POST(self):
        methods={'/api/chronology':chronology,'/api/morphometry':morphometry,'/api/spatial':spatial}
        if self.path not in methods:return self.reply({'error':'Not found'},status=404)
        try:
            n=int(self.headers.get('Content-Length','0'))
            if not 0<n<=5_000_000:raise ValueError('Request must be between 1 byte and 5 MB.')
            raw=json.loads(self.rfile.read(n))['csv'];self.reply(methods[self.path](raw))
        except (ValueError,KeyError,TypeError) as e:self.reply({'error':str(e)},status=400)
        except Exception:self.reply({'error':'Analysis failed. Check the input schema and server logs.'},status=500)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--host',default='127.0.0.1');p.add_argument('--port',type=int,default=int(os.environ.get('PORT','8765')));a=p.parse_args();print(f'ArchaeoRx at http://{a.host}:{a.port}',flush=True);ThreadingHTTPServer((a.host,a.port),Handler).serve_forever()
