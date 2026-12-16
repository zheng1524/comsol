"""Offline viewer with the actual FEM boundary nodes (in micrometres), contact and CAD layers."""
import json,base64
from motion import tracks,compact
from plots import read,DATA,OUT,cs,ROOT

def main():
    packet = dict(motion={e:[compact(z) for z in rows] for e,rows in tracks().items()},
         labels=[read(DATA/f"{name}.json")["labels"] for name in ("selected","reserve")],colors=cs)
    html = (ROOT/"viewer.template.html").read_text(encoding="utf8")
    html = html.replace("@@payload@@",json.dumps(packet,separators=(",",":")))
    for p in OUT.glob("0*.png"):
        html = html.replace("@@"+p.stem[:2]+"@@","data:image/png;base64,"+base64.b64encode(p.read_bytes()).decode())
    assert "@@" not in html
    (ROOT/"output"/"MAG003.html").write_text(html,encoding="utf8")
if __name__=="__main__":
    main()
