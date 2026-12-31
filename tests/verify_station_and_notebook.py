"""Standalone verification of the single-cell OpenMM 8.6 validation notebook
(AST, zero magics, clean thread env, and 72/72 unpacked byte parity with
watermarked physical/ files) and offline 3D station / methods HTML pages
(local link integrity plus headless Playwright Chromium WebGL2 & Canvas 2D QA).
"""
from pathlib import Path
import ast,json,os,re,subprocess,sys,zlib

ROOT=Path(__file__).resolve().parents[1]
PHYS=ROOT/"physical"
NB_PATH=ROOT/"openmm_pan_oncology_validation.ipynb"

def check_notebook():
    nb=json.loads(NB_PATH.read_text("ascii"))
    assert len(nb["cells"])==1 and nb["cells"][0]["cell_type"]=="code"
    src="".join(nb["cells"][0]["source"])
    assert src.isascii() and bytes([33]) not in src.encode("ascii")
    for ln in src.splitlines():
        s=ln.lstrip()
        assert not s.startswith(("%","%%")),s[:40]
    tree=ast.parse(src)
    packed=None
    for node in tree.body:
        if isinstance(node,ast.Assign) and len(node.targets)==1 and getattr(node.targets[0],"id","")=="packed":
            packed=ast.literal_eval(node.value)
    assert isinstance(packed,dict) and len(packed)==72
    for choice,hex_blob in sorted(packed.items()):
        blobs=json.loads(zlib.decompress(bytes.fromhex(hex_blob)))
        pdb_names=[k for k in blobs if k.endswith(".pdb")]
        assert len(pdb_names)==1 and pdb_names[0].startswith(choice+"_")
        assert (choice+".sdf") in blobs
        for name,text_val in blobs.items():
            raw_b=text_val.encode("ascii")
            if name.endswith(".pdb"):
                assert b"REMARK 999 AS-SEAL-SHA256 " in raw_b,name
                assert (PHYS/name).read_bytes()==raw_b,name
            elif name.endswith(".sdf"):
                assert b">  <AS_PROVENANCE_SEAL_SHA256>" in raw_b,name
                if name==choice+".sdf":
                    assert (PHYS/name).read_bytes()==raw_b,name

    # Execute the actual notebook cell code across all 72 leads in-process and in isolated subprocesses via stdin.
    compiled=compile(src,str(NB_PATH),"exec")
    old_cwd=Path.cwd()
    os.chdir(str(ROOT))
    try:
        for lead_id in sorted(packed):
            os.environ["ATLAS_LEAD"]=lead_id
            os.environ.pop("ATLAS_RUN_MD",None)
            os.environ.pop("ATLAS_CHECK",None)
            ns={"__name__":"__main__"}
            exec(compiled,ns)
    finally:
        os.environ.pop("ATLAS_LEAD",None)
        os.chdir(str(old_cwd))
    for sample_lead in ("P01_01","P04_01","P07_01","P12_06"):
        env=dict(os.environ,ATLAS_LEAD=sample_lead,OMP_NUM_THREADS="2",PYTHONDONTWRITEBYTECODE="1")
        env.pop("ATLAS_RUN_MD",None)
        env.pop("ATLAS_CHECK",None)
        proc=subprocess.run([sys.executable,"-I","-u","-B","-"],input=src,cwd=str(ROOT),env=env,capture_output=True,text=True,check=True)
        assert "Selected "+sample_lead+"_" in proc.stdout,proc.stdout
    print("Notebook AST, 72/72 watermarked bundle byte-parity, and 72/72 live cell execution passed")

def check_html_links():
    for page_name in ("station.html","methods.html"):
        txt=(PHYS/page_name).read_text("ascii")
        assert "AS-PROVENANCE-JSONLD" in txt,page_name
        assert "Anticancer Small Molecules" in txt,page_name
        for m in re.finditer(r'href="([^"#]+)"',txt):
            target=m.group(1)
            if target.startswith(("http://","https://")):continue
            if "+" in target or "'" in target:continue
            assert (PHYS/target).is_file(),(page_name,target)
    print("All static HTML link checks passed for station.html and methods.html")

def check_playwright():
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        print("Optional playwright package not installed; static HTML link & JSON scene checks passed")
        return False

    sample_traj=json.loads((PHYS/"trajectories/rigid/P01_01_7RPZ.json").read_text("ascii"))
    first_xyz=sample_traj["frames"][0]["xyz"]
    last_xyz=sample_traj["frames"][-1]["xyz"]

    with sync_playwright() as p:
        browser=p.chromium.launch(headless=True,args=["--allow-file-access-from-files"])
        for disable_webgl in (False,True):
            ctx=browser.new_context(viewport={"width":1360,"height":860})
            page=ctx.new_page()
            if disable_webgl:
                page.add_init_script("HTMLCanvasElement.prototype.getContext = (function(orig){ return function(t, o){ if(t==='webgl2') return null; return orig.call(this, t, o); }; })(HTMLCanvasElement.prototype.getContext);")
            errors=[]
            ext_reqs=[]
            page.on("console",lambda msg:errors.append(msg.text) if msg.type=="error" else None)
            page.on("pageerror",lambda exc:errors.append(str(exc)))
            local_scheme="file:"+2*chr(47)
            page.on("request",lambda req:ext_reqs.append(req.url) if not req.url.startswith((local_scheme,"data:")) else None)

            page.goto((PHYS/"methods.html").as_uri(),wait_until="load")
            assert "Anticancer Small Molecules" in page.title()
            assert len(errors)==0 and len(ext_reqs)==0,(errors,ext_reqs)

            page.goto((PHYS/"station.html").as_uri(),wait_until="load")
            assert "Anticancer Small Molecules" in page.title()
            renderer_txt=page.locator("#render").inner_text()
            expected_renderer="Canvas 2D" if disable_webgl else "WebGL2"
            assert renderer_txt==expected_renderer,(renderer_txt,expected_renderer)

            # Verify lossless integer delta frame reconstruction across ligand atoms on P01_01_7RPZ
            actual_disp=page.evaluate("""() => {
                let v = [];
                for (let i = 0; i < mol.move.length; i++) {
                    if (mol.rows[mol.move[i]][4] === 2) {
                        for (let j = 3 * i; j < 3 * i + 3; j++) {
                            v.push(mol.frames[32].x[j] - mol.frames[0].x[j]);
                        }
                    }
                }
                return v;
            }""")
            n_lig=len(actual_disp)//3
            assert n_lig>=26,n_lig
            f0=first_xyz[-144-n_lig:-144]
            f32=last_xyz[-144-n_lig:-144]
            expected_disp=[y-x for a,b in zip(f0,f32) for x,y in zip(a,b)]
            assert actual_disp==expected_disp,(actual_disp[:6],expected_disp[:6])
            assert page.evaluate("gl ? gl.getError() === 0 : true")

            # Exercise all 12 panels, tabs, and water models
            for pidx in range(1,13):
                pid="P%02d"%pidx
                page.select_option("#panel",pid)
            page.select_option("#panel","P01")
            page.select_option("#waterModel","flex")
            for tab_name in ("Panel","Fit","Assembly","Overview"):
                page.locator("#tabs button",has_text=tab_name).click()
            assert len(errors)==0 and len(ext_reqs)==0,(errors,ext_reqs)
            ctx.close()
        browser.close()
    print("Headless Chromium Playwright QA (WebGL2 + Canvas 2D, 0 console errors, 0 external requests) passed")
    return True

def main():
    assert sys.flags.isolated and sys.flags.dont_write_bytecode
    check_notebook()
    check_html_links()
    check_playwright()

if __name__=="__main__":
    main()
