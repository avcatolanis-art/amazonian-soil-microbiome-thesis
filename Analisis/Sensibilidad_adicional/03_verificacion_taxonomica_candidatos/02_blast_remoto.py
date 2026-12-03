"""Envía un FASTA a BLAST del NCBI (blastn) y guarda el XML. Uso: python3 02_blast_remoto.py consulta.fasta BASE salida.xml"""
import sys, time, re, urllib.request, urllib.parse
fasta, db, out = sys.argv[1:4]
URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
data = urllib.parse.urlencode({"CMD": "Put", "PROGRAM": "blastn", "DATABASE": db, "QUERY": open(fasta, encoding="utf-8").read(),
                               "HITLIST_SIZE": "10", "MEGABLAST": "on", "TOOL": "tesis_blast"}).encode()
r = urllib.request.urlopen(urllib.request.Request(URL, data=data), timeout=120).read().decode()
rid = re.search(r"RID = (\S+)", r).group(1); rtoe = int(re.search(r"RTOE = (\d+)", r).group(1))
print("RID", rid, "espera", rtoe, flush=True); time.sleep(max(rtoe, 30))
while True:
    s = urllib.request.urlopen(f"{URL}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}", timeout=120).read().decode()
    st = re.search(r"Status=(\w+)", s).group(1); print("estado", st, flush=True)
    if st == "READY": break
    if st in ("FAILED", "UNKNOWN"): sys.exit("fallo " + st)
    time.sleep(60)
open(out, "wb").write(urllib.request.urlopen(f"{URL}?CMD=Get&FORMAT_TYPE=XML&RID={rid}", timeout=300).read())
print("guardado", out, flush=True)
