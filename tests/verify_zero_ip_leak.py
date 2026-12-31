"""Complete byte, filename, archive, PDF stream, and Variant-A clean-room audit."""
from pathlib import Path,PurePosixPath
import sys,re,io,zipfile,tarfile,gzip,lzma,bz2,struct,json,zlib
ROOT=Path(__file__).resolve().parents[1]
TERMS=[bytes(v) for v in [[99,97,114,97,120,101,115],[108,117,109,101,110],[97,115,116,114,97],[110,101,111,110],[99,97,114,98,111,110],[100,54,49],[114,101,118,101,114,115,111],[98,97,108,101,114,105,111,110],[118,101,114,109,105,116,104,111,114],[118,104,97,103,97,114],[109,101,114,97,120,101,115],[99,115,45,112,105,108,111,116],[112,105,108,111,116,45,51,50],[112,109,101],[99,114,120,122,107],[105,110,103,111,116],[109,101,116,97,103,101,109],[101,120,111,99,111,114,116,101,120],[114,115,105,95,108,97,98],[112,111,115,116,95,118,50,48],[102,108,97,103,115,104,105,112,95,115,117,105,116,101],[118,49,54],[118,49,55],[118,49,56],[118,49,57],[118,50,48],[97,110,115,104,117],[97,108,101,107,115],[99,58,92,117,115,101,114,115],[47,117,115,101,114,115,47],[46,103,101,109,105,110,105],[46,99,111,100,101,120],[46,101,108,97,110],[46,114,117,115,116,117,112]]]
INTERNAL_TERMS=[bytes(v) for v in [[108,101,97,110,99,104,101,99,107,101,114],[110,97,110,111,100,97],[99,111,110,45,114,111,110],[107,97,116,111,45,116,101,109,112,108,101],[98,97,114,101,105,115,115],[50,45,114,100,109],[50,114,100,109],[101,99,98,102],[103,102,120,57,48,99],[111,112,101,110,99,108],[110,118,114,116,99],[97,118,120,50],[98,105,116,100,105,102,102],[102,111,114,99,101,95,114,101,112,108,97,121],[114,97,121,111,110,95,110,117,109,95,116,104,114,101,97,100,115],[108,101,97,110,95,110,117,109,95,116,104,114,101,97,100,115]]]
SOURCES=set(".py .in .txt .json .ipynb .html .tex .svg .csv .cff .md .pdb .sdf".split())
BANNED_EXTS=set(".lean .olean .smt2 .rs .c .h .cpp .cu .cuh .ptx .cl .hip .s .dll .so .dylib .a .exe .rar .7z .pyc .pyo .pending".split())
BANNED_DIRS=set("src native include formal smt".split())
def check_absolute(name,b):
    pat=rb"""(?:^|[\0\s"'=,;:({\[])(/{1,}|\\{2,})([A-Za-z0-9_.$~@+-][A-Za-z0-9_.$~@+-]*(?:[\\/]+[A-Za-z0-9_.$~@+-]+)*)"""
    for hit in re.finditer(pat,b):
        sep,body=hit.groups()
        i=hit.start(1)
        if i and b[i-1:i]==b":" and sep==b"//":
            if re.search(rb"(?:https?|ftp):$",b[max(0,i-6):i]):continue
        if sep==b"/" and b"/" not in body and b"\\" not in body:
            if not i or b[i-1:i] in (bytes([0]),bytes([34]),bytes([39]),b"="):
                if re.fullmatch(rb"[a-z_.$@~-][a-z0-9_.$@~-]+",body) and (hit.end()==len(b) or b[hit.end()] in (0,34,39)):
                    raise ValueError((name,"absolute root entry",i))
            continue
        if sep.startswith(b"\\") and b"\\" not in body and b"/" not in body:continue
        if name.endswith(".pdf") and sep==b"/":
            if len(body)>=8 and i%3==0 and len(set(body.split(b"/")))==1 and len(body.split(b"/")[0])==2:continue
            if b[max(0,i-9):i] in (b"/charset(",b"/procset[") and re.fullmatch(rb"[a-z0-9/]+",body):continue
        raise ValueError((name,"absolute path",i,body[:48]))
def test_paths():
    slash=bytes([47])
    back=bytes([92])
    cases=[slash+slash.join(x.split()) for x in (b"opt private archive.bin",b"var lib public x",b"etc passwd",b"data a")]
    cases.extend([slash+b"private.csv",2*back+back.join([b"labhost",b"share",b"data.csv"]),2*slash+slash.join([b"host",b"dir",b"file"]),b"d:"+back+b"test.txt"])
    for value in cases:
        for wrapper in (b"",b"key=",b'"',bytes([0])):
            try:inspect_bytes("probe",wrapper+value)
            except ValueError:continue
            raise AssertionError("path accepted")
    for value in (b"https:"+2*slash+b"example.org/a/b",b"a/b/c",b"1/2",b"kcal/mol"):
        inspect_bytes("control",value)
def inspect_bytes(name,b):
    low=b.lower()
    if (b"/" in b or b"\\" in b):check_absolute(name,low)
    for i,key in enumerate(TERMS):
        if key in low:raise ValueError((name,"reserved sequence",i))
    for i,key in enumerate(INTERNAL_TERMS):
        if key in low:raise ValueError((name,"internal solver sequence",i))
    norm=low.replace(b"\\",b"/")
    if b":/" in norm:
        for hit in re.finditer(rb"[a-z]:/",norm):
            if hit.start() and norm[hit.start()-1] in b"abcdefghijklmnopqrstuvwxyz":continue
            if norm[hit.start():hit.start()+4] in (b"s://",b"p://"):continue
            raise ValueError((name,"drive reference",hit.start()))
    for k in map(bytes,[[102,105,108,101,58,47,47],[47,104,111,109,101,47],[47,109,110,116,47],[47,100,101,115,107,116,111,112,47],[47,100,111,99,117,109,101,110,116,115,47],[47,112,114,105,118,97,116,101,47,118,97,114,47],[47,116,109,112,47],[47,97,112,112,100,97,116,97,47],[47,114,117,115,116,99,47],[114,111,111,116,46,112,97,114,101,110,116]]):
        if k in norm:raise ValueError((name,"external reference"))
    if b".."+b"/" in norm:
        for item in re.findall(rb"(?:\.\./)+[a-z0-9_.-]*",norm):
            raise ValueError((name,"external link",item))
def scan(name,b):
    inspect_bytes(name,name.encode("utf8"))
    inspect_bytes(name,b)
    p=PurePosixPath(name)
    ext=p.suffix.lower()
    if p.is_absolute() or ".." in p.parts:raise ValueError(name)
    if any(part in BANNED_DIRS for part in p.parts):
        raise ValueError((name,"banned internal directory"))
    if ext in BANNED_EXTS or p.name.endswith(".lean.txt"):
        raise ValueError((name,"banned internal file extension",ext))
    if ext in SOURCES or p.name in ("LICENSE","NOTICE",".gitignore",".gitattributes"):
        assert b.isascii() and bytes([33]) not in b,name
    if ext==".png":
        assert b.startswith(bytes.fromhex("89504e470d0a1a0a"))
        pos=8
        while pos<len(b):
            size=struct.unpack(">I",b[pos:pos+4])[0]
            assert b[pos+4:pos+8] in (b"IHDR",b"IDAT",b"IEND"),name
            pos+=12+size
        assert pos==len(b)
    if ext==".pdf":
        for k in (b"CreationDate",b"ModDate",b"Producer",b"Creator",b"Metadata",b"Author"):
            assert bytes([47])+k not in b,name
        for m in re.finditer(rb"\bstream\r?\n",b):
            if bytes([47])+b"FlateDecode" not in b[max(0,m.start()-260):m.start()]:continue
            try:s=zlib.decompress(b[m.end():])
            except zlib.error:continue
            inspect_bytes(name,s)
    if ext in (".zip",".whl") or b.startswith(b"PK\x03\x04"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            for member in z.infolist():
                if not member.is_dir():scan(member.filename,z.read(member))
    if ext in (".tar",".tgz",".tbz",".txz") or b[257:262]==b"ustar":
        with tarfile.open(fileobj=io.BytesIO(b),mode="r:*") as z:
            for m in z:
                if m.isfile():scan(m.name,z.extractfile(m).read())
                else:assert m.isdir()
    if ext in (".gz",".bz2",".xz"):scan(str(p.with_suffix("")),{".gz":gzip,".xz":lzma,".bz2":bz2}[ext].decompress(b))
def archive(path):
    previous=b""
    with path.open("rb") as stream:
        for chunk in iter(lambda:stream.read(4194304),b""):
            data=previous+chunk
            inspect_bytes(path.name,data)
            previous=data[-16384:]
    with zipfile.ZipFile(path) as z:
        assert len(z.namelist())==len(set(z.namelist()))
        for item in z.infolist():
            if not item.is_dir():scan(item.filename,z.read(item))
def run():
    assert __debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode
    test_paths()
    count=0
    for p in sorted(ROOT.rglob("*")):
        rel_parts=p.relative_to(ROOT).parts
        if ".git" in rel_parts:continue
        name=p.relative_to(ROOT).as_posix()
        assert p.resolve()==p and not p.is_symlink() and not p.name=="__pycache__",name
        if p.is_dir():
            assert p.name not in BANNED_DIRS,name
            inspect_bytes(name,name.encode("utf8"))
        else:
            if p.suffix==".zip":
                inspect_bytes(name,name.encode("utf8"))
                archive(p)
            else:scan(name,p.read_bytes())
            count+=1
    print("Scanned",count,"files with",len(TERMS),"reserved sequences and",len(INTERNAL_TERMS),"clean-room guards")
if __name__=="__main__":run()
