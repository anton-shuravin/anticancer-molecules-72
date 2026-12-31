"""Deterministic release manifest, cryptographic provenance Merkle verification,
cross-table scientific consistency audit, and ZIP_STORED archive builder/verifier
for Anticancer Small Molecules (72 computational leads across 12 oncology panels).
"""
from collections import Counter
from pathlib import Path
import ast,csv,hashlib,json,math,os,sys,zipfile

ROOT=Path(__file__).resolve().parents[1]
PHYS=ROOT/"physical"
OUT=ROOT/"results"
IN=ROOT/"inputs"
MAN=ROOT/"release.json"
ZIP=ROOT/"distribution.zip"
LEDGER=ROOT/"PROVENANCE_MERKLE_LEDGER.json"

AUTHOR_TAG="Anton Shuravin"
LICENSE_ID="LicenseRef-AS-HAM-1.0"

def digest(b):
    return hashlib.sha256(b).digest().hex(".")

def sha(p):
    return digest(p.read_bytes())

def load(p):
    return json.loads(p.read_text("ascii"))

def compute_merkle_root(leaves_hex):
    if not leaves_hex:
        return digest(b"")
    layer=[bytes.fromhex(h.replace(".","")) for h in sorted(leaves_hex)]
    while len(layer)>1:
        nxt=[]
        for i in range(0,len(layer),2):
            left=layer[i]
            right=layer[i+1] if i+1<len(layer) else left
            nxt.append(hashlib.sha256(left+right).digest())
        layer=nxt
    return layer[0].hex(".")

def verify_pdb_watermark(p):
    raw=p.read_text("ascii")
    lines=raw.splitlines()
    assert lines[0]=="REMARK 999 AS-PROVENANCE COPYRIGHT (C) 2026 ANTON SHURAVIN",p.name
    assert lines[1]==f"REMARK 999 AS-LICENSE {LICENSE_ID} NO-AI-TRAINING DEFENSIVE-PRIOR-ART",p.name
    assert lines[2].startswith("REMARK 999 AS-SEAL-SHA256 "),p.name
    seal=lines[2].split()[-1]
    body="\n".join(lines[3:])+("\n" if raw.endswith("\n") else "")
    coord_sha=digest(body.encode("ascii"))
    expected=digest(f"{AUTHOR_TAG}|{LICENSE_ID}|PDB|{p.stem}|{coord_sha}".encode("ascii"))
    assert seal==expected,p.name
    return seal

def verify_sdf_watermark(p):
    raw=p.read_text("ascii")
    assert ">  <AS_PROVENANCE_RIGHTS>\n" in raw and ">  <AS_PROVENANCE_SEAL_SHA256>\n" in raw,p.name
    seal=raw.split(">  <AS_PROVENANCE_SEAL_SHA256>\n",1)[1].splitlines()[0].strip()
    ctab=raw.split("M  END")[0]+"M  END"
    ctab_sha=digest(ctab.encode("ascii"))
    expected=digest(f"{AUTHOR_TAG}|{LICENSE_ID}|SDF|{p.stem}|{ctab_sha}".encode("ascii"))
    assert seal==expected,p.name
    return seal

def verify_provenance_ledger():
    led=load(LEDGER)
    assert led["license"]==LICENSE_ID and led["rights_holder"]==AUTHOR_TAG
    assert led["tdm_reservation"]==1 and led["counts"]["leads"]==72
    assert led["counts"]["pdb_complexes"]==372 and led["counts"]["sdf_files"]==744
    leaves=[]
    pdb_files=sorted(PHYS.glob("*.pdb"))
    sdf_files=sorted(PHYS.glob("*.sdf"))+sorted((PHYS/"ligands").glob("*.sdf"))
    assert len(pdb_files)==372 and len(sdf_files)==744
    seals_map=led["artifact_seals"]
    for p in pdb_files:
        rel=p.relative_to(ROOT).as_posix()
        s=verify_pdb_watermark(p)
        assert seals_map[rel]==s,rel
        leaves.append(s)
    for p in sdf_files:
        rel=p.relative_to(ROOT).as_posix()
        s=verify_sdf_watermark(p)
        assert seals_map[rel]==s,rel
        leaves.append(s)
    for rel in ("paper/anticancer_small_molecules_72.pdf","paper/anticancer_small_molecules_72.tex","openmm_pan_oncology_validation.ipynb"):
        s=sha(ROOT/rel)
        assert seals_map[rel]==s,rel
        leaves.append(s)
    root=compute_merkle_root(leaves)
    assert led["master_merkle_root_sha256"]==root,(led["master_merkle_root_sha256"],root)
    for html_name in ("station.html","methods.html"):
        htxt=(PHYS/html_name).read_text("ascii")
        assert f'"masterMerkleRootSha256":"{root}"' in htxt,html_name
    return root

def contents(emit):
    files={}
    for p in sorted(ROOT.rglob("*")):
        rel_parts=p.relative_to(ROOT).parts
        if ".git" in rel_parts:continue
        if p==ZIP or p==MAN:continue
        if emit and p==ROOT/"distribution.pending":
            assert p.resolve()==p and not p.is_symlink() and zipfile.is_zipfile(p)
            continue
        assert p.resolve()==p and not p.is_symlink() and p.name not in (".work","__pycache__")
        if p.is_dir():continue
        name=p.relative_to(ROOT).as_posix()
        b=p.read_bytes()
        assert 0<len(b)<100000000 and not name.endswith((".pyc",".pending",".pyo",".olean")),name
        if p.suffix==".py":ast.parse(b.decode("ascii"))
        if p.suffix in (".json",".ipynb"):json.loads(b)
        files[name]=[len(b),digest(b)]
    return files

def check():
    merkle_root=verify_provenance_ledger()
    with (OUT/"leads.csv").open(encoding="ascii",newline="") as f:
        leads=list(csv.DictReader(f))
    with (OUT/"energies.csv").open(encoding="ascii",newline="") as f:
        energies=list(csv.DictReader(f))
    with (OUT/"contrast.csv").open(encoding="ascii",newline="") as f:
        contrasts=list(csv.DictReader(f))
    with (OUT/"solvent.csv").open(encoding="ascii",newline="") as f:
        solvents=list(csv.DictReader(f))

    assert len(leads)==72 and len(energies)==372*8 and len(solvents)==444
    assert len(leads[0])==62 and len(solvents[0])==19

    admet=load(OUT/"admet.json")
    assert len(admet)==72
    admet_map={r["name"]:r for r in admet}
    assert {r["label"]:r["graph"] for r in leads}=={r["name"]:r["graph"] for r in admet}
    assert Counter(r["panel"] for r in leads)=={"P%02d"%n:6 for n in range(1,13)}

    fit=load(OUT/"fit.json")
    rmse=fit["leave_one_out"]["statistics"]["nested"]["pooled"]["rmse"]
    cjson=load(OUT/"contrast.json")
    assert cjson["rmse"]==rmse and set(cjson["leads"])==set(admet_map)
    for pblock in cjson["panels"].values():
        assert "searched" not in pblock and "admissible" not in pblock

    for crow in contrasts:
        comp_sum=sum(float(crow[k]) for k in list(crow)[6:])
        assert abs(comp_sum-float(crow["margin_kcal_mol"]))<1.e-8,crow["lead"]

    e_lookup={(r["label"],r["structure"],r["salt_mM"]):(float(r["G"]),float(r["strain"])) for r in energies}
    assert len(e_lookup)==2976

    amine=load(OUT/"amine_contacts.json")
    heme=load(OUT/"heme_contacts.json")
    surface=load(OUT/"surface.json")
    stereo=load(OUT/"stereochemistry.json")
    ex_check=load(OUT/"exchange_check.json")
    novelty=load(OUT/"novelty_audit_72_leads.json")
    assert novelty["total_leads_audited"]==72
    assert novelty["pubchem_119M_exact_matches"]==0 and novelty["pubchem_119M_same_connectivity_matches"]==0
    assert novelty["surechembl_or_patent_matches_on_any_lead"]==0 and novelty["chembl_bioactive_tanimoto_ge_75_matches"]==0
    assert ex_check["clashes"]==0 and len(ex_check["cases"])==372 and sum(ex_check["cases"].values())==ex_check["pairs"]
    assert stereo["max_static_deg"]<5.0 and stereo["max_length_error_A"]<0.12
    assert max(stereo["max_omega_deg"],stereo["max_oxygen_deg"])<10.0

    above=0
    above_all_salts=0
    pos_no_def=0
    for row in leads:
        lbl=row["label"]
        adm=admet_map[lbl]
        salts=[str(s) for s in range(150,501,50)]
        controls=adm["panel"]["paired"]+["7CN1","5VCC"]
        margins=[]
        for s in salts:
            weak_t=max(adm["E"][t][s] for t in adm["tags"])
            ctrl_min=min(adm["E"][c][s] for c in controls)
            margins.append(ctrl_min-weak_t)
            pert={t:adm["E"][t][s]+amine[lbl]["delta_kcal_mol"][t] for t in adm["E"]}
            gap=min(pert[c] for c in controls)-max(pert[t] for t in adm["tags"])
            assert abs(gap-amine[lbl]["adjusted_margin"][s])<1.e-9 and gap>0.0,lbl
        assert abs(margins[0]-float(row["worst_margin"]))<1.e-9 and abs(min(margins)-float(row["minimum_salt_scan"]))<1.e-9
        assert min(margins)>0.0 and max(adm["E"][t]["150"] for t in adm["tags"])<-7.5
        above+=int(margins[0]>rmse)
        above_all_salts+=int(min(margins)>rmse)
        pos_no_def+=int(min(adm["without_deformation"].values())>0.0)
        assert float(row["strain"])<=5.5 and float(row["max_strain"])<=8.0 and float(row["min_CH_Fe_A"])>=4.5
        for t in adm["E"]:
            key=lbl+"_"+t
            ex_rec=load(OUT/"exchange"/(key+".json"))
            assert sha(PHYS/(key+".pdb"))==ex_rec["pdb"],key
            assert sha(PHYS/(key+".sdf"))==ex_rec["sdf"],key
            assert surface[key]["buried_fraction"]>=0.30,key
            for s in salts:
                g_val,st_val=e_lookup[lbl,t,s]
                assert abs(g_val-adm["E"][t][s])<1.e-9 and abs(st_val-adm["strain"][t])<1.e-9
        if lbl.startswith("P07_"):
            pdata=load(OUT/"partition"/(lbl+".json"))
            e_fac=math.exp((pdata["neutral_score"]-pdata["charged_score"])/(0.00198720425864083*310.0))
            lo,hi=[1.0+f*(e_fac-1.0) for f in pdata["ionized"]]
            assert abs(lo/hi-pdata["apparent_association_ratio"])<1.e-10
            assert abs((lo/hi)*pdata["accumulation"]-pdata["bound_pool_ratio"])<1.e-9

    assert above==47 and above_all_salts==45 and pos_no_def==29
    registry=load(IN/"crystals/index.json")
    methods=Counter(r["method"] for r in registry.values())
    assert methods["X-RAY DIFFRACTION"]==89 and methods["ELECTRON MICROSCOPY"]==1 and methods["AlphaFold DB prediction"]==1

    book=load(ROOT/"openmm_pan_oncology_validation.ipynb")
    assert len(book["cells"])==1 and set(load(OUT/"openmm.json")["topology"])==set(admet_map)
    ast.parse("".join(book["cells"][0]["source"]))
    assert (ROOT/"paper/anticancer_small_molecules_72.pdf").is_file()
    assert (ROOT/"paper/anticancer_small_molecules_72.tex").is_file()

    sys.path.insert(0,str(ROOT/"tests"))
    from verify_structures_and_routes import check_static_hbonds,check_trajectories
    hb_n,foc_n=check_static_hbonds()
    traj_n=check_trajectories(leads)

    return dict(
        leads=72,
        panels=12,
        complexes=372,
        ligand_files=372,
        trajectories=traj_n,
        rigid_trajectories=72,
        flexible_trajectories=372,
        energy_rows=2976,
        static_hbonds=hb_n,
        focused_hbonds=foc_n,
        nonbonded_pairs=ex_check["pairs"],
        static_clashes=0,
        structure_holdout_rmse=rmse,
        above_rmse_150mM=above,
        above_rmse_all_salts=above_all_salts,
        positive_all_salts=72,
        positive_without_deformation=pos_no_def,
        primary_strain_max=max(float(r["strain"]) for r in leads),
        all_pose_strain_max=max(float(r["max_strain"]) for r in leads),
        min_static_CH_Fe_A=min(float(r["min_CH_Fe_A"]) for r in leads),
        pubchem_exact_matches=0,
        surechembl_patent_matches=0,
        chembl_75_matches=0,
        cataloged_unique_precursors=novelty["registered_starting_building_blocks_in_pubchem"],
        leads_100pct_cataloged_precursors=novelty["leads_with_100pct_registered_building_blocks"],
        master_merkle_root_sha256=merkle_root,
    )

def build(emit):
    summary=check()
    files=contents(emit)
    f=dict(
        title="Anticancer Small Molecules",
        license=LICENSE_ID,
        rights_holder=AUTHOR_TAG,
        scope="in silico",
        inventory=summary,
        hash="SHA-256 dotted hex",
        files=files,
        excluded=["release.json","distribution.zip"],
    )
    manifest=(json.dumps(f,ensure_ascii=True,sort_keys=True,indent=1,allow_nan=False)+"\n").encode("ascii")
    assert MAN.resolve()==MAN
    if not emit:
        assert MAN.read_bytes()==manifest,"release.json out of date; run with --emit"
    def section(name):
        if name.startswith("physical/trajectories/comparisons/"):return 5
        if name=="physical/station.html":return 4
        if name.endswith(".ipynb"):return 3
        if name.startswith("physical/trajectories/"):return 2
        if name.startswith("physical/"):return 1
        return 0
    order=sorted([*files,"release.json"],key=lambda name:(section(name),name))
    if emit:
        out=ROOT/"distribution.pending"
        assert out.resolve()==out and ZIP.resolve()==ZIP
        with zipfile.ZipFile(out,"w",compression=zipfile.ZIP_STORED) as z:
            for key in order:
                info=zipfile.ZipInfo(key,date_time=(1980,1,1,0,0,0))
                info.create_system=3
                info.external_attr=0o100644<<16
                payload=manifest if key==MAN.name else (ROOT/key).read_bytes()
                if not key==MAN.name:
                    assert [len(payload),digest(payload)]==files[key],key
                z.writestr(info,payload)
    if emit or ZIP.exists():
        sys.path.insert(0,str(ROOT/"tests"))
        from verify_zero_ip_leak import inspect_bytes,scan
        scan(MAN.name,manifest)
        with zipfile.ZipFile(out if emit else ZIP) as z:
            assert order==z.namelist()
            z.fp.seek(z.start_dir)
            inspect_bytes(ZIP.name,z.fp.read())
            for name in order:
                expected=manifest if name==MAN.name else (ROOT/name).read_bytes()
                assert z.read(name)==expected,name
        if emit:
            os.replace(out,ZIP)
            MAN.write_bytes(manifest)
        with ZIP.open("rb") as src:
            print("Archive SHA256",hashlib.file_digest(src,"sha256").hexdigest(),ZIP.stat().st_size)
    print("Files",len(files),"manifest",sha(MAN))

if __name__=="__main__":
    assert sys.flags.isolated and sys.flags.dont_write_bytecode
    build("--emit" in sys.argv)
