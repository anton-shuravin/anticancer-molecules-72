"""Standalone verification of all 72 molecular leads, 372 explicit-hydrogen
0.001 A PDB and V3000 SDF complexes, 300 control ligand poses, 444 explicit-water
trajectories, H-bond geometry, CYP3A4 heme Fe clearance, and two-step coupling routes.

Runs offline with the Python standard library and automatically enables full RDKit
and SciPy cKDTree checks when numpy, scipy, and rdkit are installed.
"""
from pathlib import Path
import csv,json,math,sys

ROOT=Path(__file__).resolve().parents[1]
PHYS=ROOT/"physical"
OUT=ROOT/"results"

VDW_RADII_MA={
    "H":1200,"C":1700,"N":1550,"O":1520,"F":1470,"P":1800,"S":1800,
    "CL":1750,"BR":1850,"I":1980,"MG":1730,"ZN":1390,"K":1380,"FE":1320,
}

def load_json(p):
    return json.loads(p.read_text("ascii"))

def check_pdb_and_sdf_ligand_parity(label,key,is_primary,modeled_smiles):
    lig_path=PHYS/(label+".sdf") if is_primary else PHYS/"ligands"/(key+"_ligand.sdf")
    raw=lig_path.read_text("ascii")
    assert raw.splitlines()[0]==lig_path.stem and raw.count("V3000")==1,lig_path.name
    assert ">  <AS_PROVENANCE_SEAL_SHA256>" in raw,lig_path.name
    assert raw.split(">  <MODELED_SMILES>\n")[1].splitlines()[0]==modeled_smiles,key
    atoms=raw.split("M  V30 BEGIN ATOM\n")[1].split("M  V30 END ATOM")[0].splitlines()
    pdb_lines=(PHYS/(key+".pdb")).read_text("ascii").splitlines()
    assert any(ln.startswith("REMARK 999 AS-SEAL-SHA256 ") for ln in pdb_lines[:6]),key
    het_rows=[ln for ln in pdb_lines if ln.startswith("HETATM") and ln[21]=="L"]
    assert len(het_rows)==len(atoms)>=26,key
    for idx,(rec,row) in enumerate(zip(atoms,het_rows),1):
        toks=rec.split()
        chg=next((int(z[4:]) for z in toks if z.startswith("CHG=")),0)
        assert int(toks[2])==idx and toks[3].upper()==row[76:78].strip(),key
        pdb_chg=int(row[78:80].strip()[::-1] or 0)
        assert chg==pdb_chg,key
        for z,col in zip(toks[4:7],(30,38,46)):
            assert abs(float(z)-float(row[col:col+8]))<1.e-6,key

def check_static_hbonds():
    with (OUT/"static_contacts.csv").open(encoding="ascii",newline="") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==488,len(rows)
    focused_n=0
    by_struct={}
    for r in rows:
        by_struct.setdefault(r["lead"]+"_"+r["structure"],[]).append(r)
    for key,items in by_struct.items():
        pdb_lines=(PHYS/(key+".pdb")).read_text("ascii").splitlines()
        atoms=[s for s in pdb_lines if s.startswith(("ATOM","HETATM"))]
        for r in items:
            a,b,e=int(r["exchange_D"])-1,int(r["exchange_H"])-1,int(r["exchange_A"])-1
            for idx in (a,b,e):
                assert int(atoms[idx][6:11])==idx+1,key
            pos=lambda idx:[float(atoms[idx][k:k+8]) for k in (30,38,46)]
            x,y,z=pos(a),pos(b),pos(e)
            assert atoms[b][76:78].strip()=="H",key
            assert atoms[a][76:78].strip() in ("N","O","S") and atoms[e][76:78].strip() in ("N","O","S"),key
            assert not (atoms[a][21]=="L")==(atoms[e][21]=="L"),key
            ha=math.dist(y,z)
            dh=math.dist(x,y)
            da=math.dist(x,z)
            cos_v=(da*da-dh*dh-ha*ha)/(2.0*dh*ha)
            deg=math.degrees(math.acos(min(1.0,max(-1.0,-cos_v))))
            assert abs(ha-float(r["HA_A"]))<1.e-7 and abs(da-float(r["DA_A"]))<1.e-7,key
            assert abs(deg-float(r["DHA_deg"]))<1.e-5 and dh<1.6,key
            focused_n+=int(r["focused"])
    assert focused_n==15,focused_n
    return len(rows),focused_n

def check_heme_clearance(leads):
    for row in leads:
        lbl=row["label"]
        key=lbl+"_5VCC"
        pdb_lines=(PHYS/(key+".pdb")).read_text("ascii").splitlines()
        atoms=[s for s in pdb_lines if s.startswith(("ATOM","HETATM"))]
        fe_xyz=None
        lig_atoms={}
        for idx,s in enumerate(atoms):
            el=s[76:78].strip().upper()
            xyz=[float(s[k:k+8]) for k in (30,38,46)]
            if el=="FE":
                fe_xyz=xyz
            if s[21]=="L":
                lig_atoms[idx]=(el,xyz)
        assert fe_xyz is not None,key
        adj={idx:set() for idx in lig_atoms}
        for ln in pdb_lines:
            if not ln.startswith("CONECT"):continue
            ids=[int(ln[k:k+5])-1 for k in range(6,len(ln),5)]
            u=ids[0]
            if u in adj:
                for v in ids[1:]:
                    if v in adj:
                        adj[u].add(v)
                        adj[v].add(u)
        ch_dists=[
            math.dist(xyz,fe_xyz)
            for idx,(el,xyz) in lig_atoms.items()
            if el=="C" and any(lig_atoms[n][0]=="H" for n in adj[idx])
        ]
        min_ch_fe=min(ch_dists)
        assert min_ch_fe>=4.50 and abs(min_ch_fe-float(row["min_CH_Fe_A"]))<1.e-3,(lbl,min_ch_fe,row["min_CH_Fe_A"])

def check_trajectories(leads):
    traj_root=PHYS/"trajectories"
    rigid_files=sorted((traj_root/"rigid").glob("*.json"))
    flex_files=sorted((traj_root/"flexible").glob("*.json"))
    comp_files=sorted((traj_root/"comparisons").glob("*.json"))
    assert len(rigid_files)==72 and len(flex_files)==72 and len(comp_files)==300
    for group_files in (rigid_files,flex_files,comp_files):
        for p in group_files:
            d=load_json(p)
            s=d["summary"]
            assert s["steps"]==256 and s["waters"]==48 and len(d["frames"])==33 and len(d["samples"])==64,p.name
            wb_pct=100.0*sum(bool(fr["bridges"]) for fr in d["samples"])/64.0
            db_pct=100.0*sum(bool(fr["distinct_bridges"]) for fr in d["samples"])/64.0
            assert abs(wb_pct-s["water_bridge_retention_pct"])<1.e-9,p.name
            assert abs(db_pct-s["distinct_bridge_retention_pct"])<1.e-9,p.name
    return len(rigid_files)+len(flex_files)+len(comp_files)

def run_rdkit_and_ckdtree_checks(leads,admet_by_name):
    try:
        import numpy as np
        from scipy.spatial import cKDTree
        from rdkit import Chem
        from rdkit.Chem import Descriptors,FilterCatalog,rdMolDescriptors
    except ImportError:
        print("Optional numpy/scipy/rdkit packages not in active interpreter; stdlib coordinate checks passed")
        return False

    params=FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    catalog=FilterCatalog.FilterCatalog(params)

    for row in leads:
        lbl=row["label"]
        adm=admet_by_name[lbl]
        mol_n=Chem.MolFromSmiles(row["neutral"])
        mol_m=Chem.MolFromSmiles(row["modeled"])
        assert mol_n is not None and mol_m is not None,lbl
        assert not catalog.HasMatch(mol_n),lbl
        mw=Descriptors.MolWt(mol_n)
        tpsa=rdMolDescriptors.CalcTPSA(mol_n)
        hbd=rdMolDescriptors.CalcNumHBD(mol_n)
        rot=rdMolDescriptors.CalcNumRotatableBonds(mol_n)
        assert abs(mw-float(row["MW"]))<0.05 and abs(tpsa-float(row["TPSA"]))<0.05,lbl
        assert hbd==int(row["HBD"]) and rot==int(row["rotors"])<=8,lbl
        if adm["panel"]["brain"]:
            assert mw<=425.0 and 40.0<=tpsa<=72.0 and hbd<=2 and 1.6<=float(row["logD_7.4"])<=3.4,lbl
        stages=adm["stages"]
        assert len(stages)==2,lbl
        step1_out=Chem.CanonSmiles(stages[0]["output"])
        assert Chem.CanonSmiles(stages[1]["inputs"][0])==step1_out or Chem.CanonSmiles(stages[1]["inputs"][1])==step1_out,lbl
        assert Chem.CanonSmiles(stages[1]["output"])==Chem.CanonSmiles(row["neutral"]),lbl
        for st in stages:
            assert st["forward"]>=1 and st["reverse"]>=1,lbl
            for inp in st["inputs"]:
                assert Chem.MolFromSmiles(inp) is not None,lbl
        lig_mol=Chem.MolFromMolFile(str(PHYS/(lbl+".sdf")),removeHs=False,sanitize=True)
        assert lig_mol is not None and lig_mol.GetNumAtoms()>=26,lbl

    from collections import Counter,defaultdict
    ex_check=load_json(OUT/"exchange_check.json")
    total_pairs=0
    checked_complexes=0
    for pdb_p in sorted(PHYS.glob("*.pdb")):
        key=pdb_p.stem
        rec=load_json(OUT/"exchange"/(key+".json"))
        sdf_p=PHYS/(key+".sdf")
        records=[]
        adj=defaultdict(Counter)
        for line in pdb_p.read_text("ascii").splitlines():
            if line.startswith(("ATOM","HETATM")):
                assert int(line[6:11])==len(records)+1 and len(line)==80,key
                q=line[78:80].strip()
                records.append((
                    line[76:78].strip().upper(),
                    int(q[::-1]) if q else 0,
                    [int(line[i:i+8].strip().replace(".","")) for i in (30,38,46)],
                ))
            elif line.startswith("CONECT"):
                k=[int(line[i:i+5])-1 for i in range(6,len(line),5)]
                adj[k[0]].update(k[1:])
        raw_sdf=sdf_p.read_text("ascii")
        assert "V3000" in raw_sdf and raw_sdf.rstrip().endswith("$$$$"),key
        atom_sec=raw_sdf.split("M  V30 BEGIN ATOM\n")[1].split("M  V30 END ATOM")[0].splitlines()
        assert len(atom_sec)==len(records)==rec["n"],key
        metal=set()
        bond_cnt=0
        for btxt in raw_sdf.split("M  V30 BEGIN BOND\n")[1].split("M  V30 END BOND")[0].splitlines():
            w,a,b=map(int,btxt.split()[3:6])
            a-=1
            b-=1
            if w==9:
                metal.add((min(a,b),max(a,b)))
                w=1
            assert adj[a][b]==adj[b][a]==w,key
            bond_cnt+=1
        assert sum(map(len,adj.values()))==2*bond_cnt,key

        n=len(records)
        x=np.array([v[2] for v in records],dtype=np.int64)
        r=np.array([VDW_RADII_MA[v[0]] for v in records],dtype=np.int64)
        for k_idx,nbrs in adj.items():
            if records[k_idx][0]=="H":
                assert len(nbrs)==1,key
                if records[next(iter(nbrs))][0] in ("N","O"):
                    r[k_idx]=1000
        for i_m,j_m in metal:
            del adj[i_m][j_m]
            del adj[j_m][i_m]
        near=set(metal)
        for i_idx in range(n):
            z=set(adj[i_idx])
            for j_idx in adj[i_idx]:
                z.update(adj[j_idx])
                for k_idx in adj[j_idx]:
                    z.update(adj[k_idx])
            near.update((i_idx,k_idx) for k_idx in z if k_idx>i_idx)
        eligible_pairs=n*(n-1)//2-len(near)
        assert eligible_pairs==rec["grid"]["pairs"]==ex_check["cases"][key],key
        total_pairs+=eligible_pairs
        pairs=cKDTree(x).query_pairs(4200,output_type="ndarray")
        if len(pairs):
            ii,jj=pairs.T
            diff=x[ii]-x[jj]
            sq=np.sum(diff*diff,axis=1)
            lim=r[ii]+r[jj]
            idx_bad=np.flatnonzero(sq<(lim-348)**2)
            assert all(tuple(p_ij) in near for p_ij in pairs[idx_bad].tolist()),key
        checked_complexes+=1
    assert checked_complexes==372 and total_pairs==ex_check["pairs"],(checked_complexes,total_pairs)
    print("RDKit 2-step synthesis, PDB/V3000 isomorphism, and cKDTree",total_pairs,"nonbonded pair 0-clash checks passed")
    return True

def main():
    assert sys.flags.isolated and sys.flags.dont_write_bytecode
    with (OUT/"leads.csv").open(encoding="ascii",newline="") as f:
        leads=list(csv.DictReader(f))
    assert len(leads)==72,len(leads)
    admet=load_json(OUT/"admet.json")
    assert len(admet)==72
    admet_by_name={r["name"]:r for r in admet}
    complex_count=0
    for row in leads:
        lbl=row["label"]
        adm=admet_by_name[lbl]
        primary=adm["tags"][0]
        for tag in adm["E"]:
            key=lbl+"_"+tag
            check_pdb_and_sdf_ligand_parity(lbl,key,tag==primary,adm["smiles"])
            complex_count+=1
    assert complex_count==372,complex_count
    hb_n,foc_n=check_static_hbonds()
    check_heme_clearance(leads)
    traj_n=check_trajectories(leads)
    full_chem=run_rdkit_and_ckdtree_checks(leads,admet_by_name)
    print("Verified 72 leads,",complex_count,"PDB/SDF complexes,",hb_n,"H-bonds (",foc_n,"focused ),",traj_n,"trajectories, full_chem=",full_chem)

if __name__=="__main__":
    main()
