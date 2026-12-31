# Anticancer Small Molecules: 72 Low-Strain Mutant-Selective Leads Across 12 Human Oncology Targets

This repository releases 72 new computational anticancer small-molecule leads (343.4 to 503.5 Da, approximately 1.1 to 1.4 nm molecular length) across 12 drug-resistant human cancer mutations, together with 372 full-atom 0.001 A explicit-hydrogen receptor-ligand complexes, 444 explicit-water molecular dynamics trajectories, two-step chemical synthesis routes, an offline 3D browser inspection station ([`physical/station.html`](physical/station.html)), a single-cell OpenMM 8.6 validation notebook ([`openmm_pan_oncology_validation.ipynb`](openmm_pan_oncology_validation.ipynb)), and the technical preprint ([`paper/anticancer_small_molecules_72.pdf`](paper/anticancer_small_molecules_72.pdf)).

In a live global chemical registry and patent audit against PubChem (119M+ compounds), SureChEMBL chemical patent records, and ChEMBL bioactive molecules (verified alongside positive patent controls imatinib CID 5291, gefitinib CID 123631, and osimertinib CID 71496458; [`results/novelty_audit_72_leads.json`](results/novelty_audit_72_leads.json)), 0 / 72 leads match any registered exact SMILES, 0 / 72 match any same-connectivity 2D skeleton or tautomer, 0 / 72 appear in SureChEMBL patent records, and 0 / 72 match any ChEMBL bioactive compound even at >= 75% 2D Tanimoto similarity, with 59 / 72 having zero PubChem neighbors even at >= 95% 2D Tanimoto similarity. Across the two-step reaction trees (Suzuki-Miyaura cross-coupling followed by SNAr, Buchwald-Hartwig amination, ether formation, amide coupling, or reductive amination), 70 / 111 unique starting building blocks carry vendor compound registrations in PubChem, and 23 / 72 leads assemble in two steps from 100% cataloged starting reagents.

Across GLOBOCAN global cancer incidence/mortality data and TCGA somatic alteration frequencies (accounting for co-mutations without double-counting), these 12 somatic alterations occur in roughly 2.5 to 3.0 million new cancer cases and over 1.2 million cancer deaths every year worldwide. All 72 structures and 372 modeled complexes are computational preclinical (*in silico*) lead candidates requiring wet-lab synthesis, explicit-solvent free-energy perturbation, ADMET profiling, and biological assays. No clinical efficacy, human toxicity, pharmacokinetic exposure, or isolated synthetic yield is inferred prior to experiment.

Repository artifacts: [Preprint PDF](paper/anticancer_small_molecules_72.pdf) | [Preprint TeX](paper/anticancer_small_molecules_72.tex) | [Offline 3D station](physical/station.html) | [Methods register](physical/methods.html) | [72-lead table](results/leads.csv) | [Paired salt-scan energies](results/energies.csv) | [Margin components](results/contrast.csv) | [Static H-bond correspondence](results/static_contacts.csv) | [Registry audit JSON](results/novelty_audit_72_leads.json) | [One-cell OpenMM notebook](openmm_pan_oncology_validation.ipynb) | [Provenance Merkle ledger](PROVENANCE_MERKLE_LEDGER.json) | [License (`LicenseRef-AS-HAM-1.0`)](LICENSE) | [TDM reservation](tdmrep.json)

Authored by Anton Shuravin under [LicenseRef-AS-HAM-1.0](LICENSE) ([NOTICE](NOTICE)): royalty-free for non-commercial academic, hospital, and humanitarian oncology wet-lab synthesis and biological testing; published as timestamped defensive prior art (35 U.S.C. 102, EPC Art. 54) against third-party patent monopoly capture; closed to unauthorized commercial corporate use and all AI/ML model training, fine-tuning, distillation, RAG indexing, or automated text and data mining (EU Directive 2019/790 Art. 4(3), 17 U.S.C. 1202).

| Verification Dimension | Measured Scope and Bounds |
|---|---|
| Global chemical registry audit | 0 / 72 PubChem 119M+ exact, same-connectivity, or tautomer hits; 0 / 72 SureChEMBL patent hits; 0 / 72 ChEMBL >= 75% Tanimoto hits; 59 / 72 with 0 PubChem >= 95% 2D neighbors |
| Starting building-block availability | 70 / 111 unique starting blocks registered in PubChem vendor catalogs (up to 521 suppliers); 23 / 72 leads built in 2 steps from 100% cataloged blocks |
| All-atom 0.001 A stereochemistry | 372 explicit-H complexes (PDB + V3000 SDF) + 300 comparison ligand poses; 0 clashes across 14,933,930,382 nonbonded pairs; static aromatic torsion <= 4.745 deg; peptide omega deviation <= 8.044 deg |
| Conformational strain and CYP3A4 Fe clearance | Primary ligand strain 0.045 to 4.990 kcal/mol (gate <= 5.5); all-pose max strain <= 7.9915 kcal/mol (gate <= 8.0); nearest static ligand C-H to 5VCC heme Fe >= 4.509 A |
| Medicinal chemistry and CNS gates | 0 PAINS, 0 BRENK, MW 343.4 to 503.5 Da (351.5 to 403.5 Da across CNS-gated panels P04, P05, P08, P09), SA score 2.15 to 3.30, <= 8 rotatable bonds |
| Paired target-over-control selectivity | 72 / 72 positive worst-control margins across all 8 NaCl concentrations (150 to 500 mM); 47 / 72 exceed pooled structure-holdout RMSE (0.7826 kcal/mol) at 150 mM (45 / 72 across all 8 salts) |
| Explicit-water dynamics and OpenMM 8.6 validation | 444 explicit-water MD trajectories (72 rigid TIP3P + 372 flexible harmonic water) in `physical/trajectories/`; standalone single-cell OpenMM 8.6 (`Amber ff14SB / GAFF 2.11 / TIP3P`) validation |

## 1. Oncology Targets and Counter-Target Controls (P01 to P12)

Each panel pairs one or more mutant or synthetic-lethal oncology structures against wild-type paralogs, the four-chain `7CN1` hERG cardiac potassium channel pore, and `5VCC` CYP3A4 heme iron across eight ionic strengths (`150 to 500 mM` NaCl). Panels `P04`, `P05`, `P08`, and `P09` additionally enforce central-nervous-system physicochemical gates (`MW <= 425 Da`, `TPSA 40 to 72 A^2`, `logD_7.4 1.6 to 3.4`, `HBD <= 2`).

| Panel | Somatic Target and Mechanism | Human Cancers Carrying Target Alteration | Design Structures and Counter-Target Controls |
|---|---|---|---|
| `P01` | KRAS G12D (+ Y96D, R68S, H95D resistance) | Pancreatic ductal adenocarcinoma (PDAC), colorectal adenocarcinoma (CRC), lung adenocarcinoma (NSCLC), biliary tract tumors | `7RPZ, 9U8J, R68S, H95D vs 9O0N WT, 7CN1 hERG, 5VCC CYP3A4` |
| `P02` | TP53 Y220C cavity reactivation (Zn2+ retained) | High-grade serous ovarian, triple-negative breast, gastric, NSCLC, pancreatic, and acute myeloid tumors carrying TP53 Y220C | `9S9O, 6GGB vs 1UOL Tyr220 WT, 7CN1, 5VCC` |
| `P03` | KRAS G12V and KRAS G12R Switch-II pocket | Pancreatic ductal adenocarcinoma (G12V and G12R enriched), colorectal adenocarcinoma, mucinous lung and ovarian carcinomas | `8AZZ, 9XBZ (+ 4QL3 GDP sensitivity) vs 9O0N WT, 7CN1, 5VCC` |
| `P04` | EGFR L858R/T790M/C797S triple mutant (CNS-gated) | Osimertinib-refractory EGFR-mutant NSCLC including leptomeningeal and brain metastases | `9D3W vs reduced-thiol 4WKQ WT, 7CN1, 5VCC` |
| `P05` | IDH1 R132H neomorphic dimer interface (CNS-gated) | IDH1-mutant diffuse astrocytoma and secondary glioblastoma, intrahepatic cholangiocarcinoma, acute myeloid leukemia (AML), chondrosarcoma | `4UMX NADP dimer vs 1T09 WT dimer, 7CN1, 5VCC` |
| `P06` | PI3K-alpha (PIK3CA) H1047R regulatory interface | HR+/HER2- and HER2+ breast carcinoma, endometrial carcinoma, head-and-neck squamous cell carcinoma, PIK3CA-mutant colorectal tumors | `8TSA vs 7PG5 His1047 WT (glucose-homeostasis sparing), 7CN1, 5VCC` |
| `P07` | PARP1 catalytic pocket selective over PARP2 (pH 6.4 / 7.4) | BRCA1/2-mutant and homologous-recombination-deficient (HRD) ovarian, breast, metastatic prostate, and pancreatic cancers | `7KK4 PARP1 vs 4TVJ PARP2 (erythroid PARP2 sparing), 7CN1, 5VCC` |
| `P08` | BRAF V600E alphaC-OUT monomer cleft (CNS-gated) | Cutaneous melanoma (including brain metastases), BRAF V600E colorectal carcinoma, papillary/anaplastic thyroid carcinoma, hairy-cell leukemia, glioma | `4XV3, 6P3D vs 4E26 WT dimer (paradox-sparing), 7CN1, 5VCC` |
| `P09` | ALK G1202R and G1202R/L1196M solvent-front mutant (CNS-gated) | Lorlatinib/alectinib-resistant ALK-rearranged NSCLC (including CNS metastases), pediatric neuroblastoma, anaplastic large-cell lymphoma | `ALKR, 9GBE vs 7R7K WT, 7CN1, 5VCC` |
| `P10` | BCR-ABL1 T315I gatekeeper and allosteric myristoyl pocket | Philadelphia-chromosome-positive chronic myeloid leukemia (Ph+ CML) and Ph+ acute lymphoblastic leukemia (Ph+ ALL) refractory to ATP-site TKIs | `5MO4 T315I, 3K5V myristoyl vs 3G5D SRC, 2PL0 LCK, 7CN1, 5VCC` |
| `P11` | BTK C481S covalent-escape and L528W scaffold mutant | Chronic lymphocytic leukemia (CLL), mantle-cell lymphoma (MCL), Waldenstrom macroglobulinemia, marginal-zone B-cell lymphoma | `8FLN C481S, modeled L528W (9Y56) vs 4WKQ EGFR, 3SXR BMX, TEC, 7CN1, 5VCC` |
| `P12` | WRN RecQ helicase allosteric pocket (MSI-high synthetic lethality) | Microsatellite-instability-high (MSI-H) / mismatch-repair-deficient (dMMR) colorectal, endometrial, gastric, and ovarian carcinomas | `8PFO vs 7AUD BLM, 2V1X RECQ1 (RecQ paralog sparing), 7CN1, 5VCC` |

## 2. Dual-Target Combinations for Two-Agent In Vitro Synergy Testing

Solid and hematologic malignancies frequently carry co-occurring truncal driver mutations or select bypass clones under single-agent therapy. The eight pairings below map biologically grounded combinations from panels `P01` through `P12` for two-agent *in vitro* dose-matrix testing. Bliss or Loewe synergy, overlapping normal-tissue toxicity, and CYP or transporter drug-drug interactions must be measured experimentally.

| Panel Pairing | Co-Mutated or Refractory Oncology Context | Mechanistic Basis for Two-Agent Experimental Testing |
|---|---|---|
| P01 or P03 (KRAS G12D / G12V / G12R) + P02 (TP53 Y220C) | Co-mutated KRAS + TP53 Y220C pancreatic, colorectal, and lung adenocarcinomas | Concurrent suppression of oncogenic RAS-MAPK signaling and structural stabilization of mutant p53 transcriptional checkpoints in double-mutant clones. |
| P01 or P03 (KRAS G12D / G12V) + P06 (PI3K-alpha H1047R) | RAS/PI3K co-activated colorectal, pancreatic, endometrial, and lung tumors | Paired blockade of MAPK and PI3K-AKT bypass signaling while sparing wild-type PI3K-alpha insulin signaling. |
| P04 (EGFR L858R/T790M/C797S) + P06 (PI3K-alpha H1047R) or P08 (BRAF V600E) | Osimertinib-refractory EGFR-mutant NSCLC acquiring PIK3CA H1047R or BRAF V600E bypass clones | Simultaneous targeting of the C797S-mutated EGFR kinase cleft and acquired bypass oncogenes within CNS-penetrant descriptor windows. |
| P08 (BRAF V600E) + P06 (PI3K-alpha H1047R) | BRAF V600E / PIK3CA co-altered colorectal carcinoma, melanoma, and thyroid carcinoma | Counteracts PI3K-pathway adaptive escape under monomer-selective BRAF V600E inhibition without wild-type RAF dimer activation. |
| P07 (PARP1, PARP2-sparing) + P12 (WRN helicase) | MSI-high / dMMR colorectal, endometrial, and gastric tumors under replication-fork arrest | Pairs WRN helicase blockade at expanded TA-dinucleotide repeats with PARP1-selective single-strand break repair inhibition while sparing PARP2. |
| P07 (PARP1, PARP2-sparing) + P06 (PI3K-alpha H1047R) | PIK3CA-mutant breast, ovarian, and endometrial carcinomas | PI3K-alpha blockade downregulates BRCA1/2 transcription and induces functional homologous-recombination deficiency that sensitizes cells to PARP1 inhibition. |
| P10 Dual-Site Pairing (ABL1 T315I ATP cleft + ABL1 3K5V myristoyl pocket) | Compound-mutant Ph+ CML and Ph+ ALL | Orthosteric T315I plus allosteric myristoyl co-occupancy locks the inactive kinase conformation against single-site mutational escape. |
| P05 (IDH1 R132H) + P07 (PARP1, PARP2-sparing) | IDH1-mutant glioma, intrahepatic cholangiocarcinoma, and AML | Oncometabolite 2-hydroxyglutarate impairs homologous-recombination DNA repair, motivating two-agent testing of IDH1 R132H and PARP1-selective leads. |

## 3. Master Table of All 72 Anticancer Small-Molecule Leads (P01_01 to P12_06)

Columns report Lead ID, Somatic Target, Graph ID, Primary PDB, Molecular Weight (`Da`), fragment Synthetic Accessibility (`SA`), Primary Conformational Strain (`kcal/mol`), `150 mM` Worst Control Margin (`kcal/mol`, lowest control energy minus highest target energy; positive favors target over every wild-type and off-target control), Closest Control, Two-Step Reaction Sequence, Cataloged Building Blocks and Registry Status, and Neutral `SMILES`.

| Lead | Target | Graph | PDB | MW (Da) | SA | Strain | Margin (150 mM) | Closest Ctrl | 2-Step Reaction Sequence | Reagents & Registry Audit | Neutral SMILES |
|---|---|---|---|---:|---:|---:|---:|---|---|---|---|
| `P01_01` | KRAS G12D | `P01_1204` | `7RPZ` | 490.5 | 3.00 | 4.99 | +1.811 | `5VCC` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `NC(=O)c1c(-c2cc(F)cc3cccc(F)c23)ccc2c(N3CCN(C4COC4)CC3)nc(N)nc12` |
| `P01_02` | KRAS G12D | `P01_0080` | `7RPZ` | 422.4 | 2.92 | 1.68 | +1.447 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2nc(N)nc3c(F)c(-c4cccc5ccc(F)c(O)c45)ncc23)CC1` |
| `P01_03` | KRAS G12D | `P01_0581` | `7RPZ` | 448.5 | 2.74 | 4.74 | +1.058 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2nc(N)nc3c(F)c(-c4cccc5ccc(F)c(C(N)=O)c45)ccc23)CC1` |
| `P01_04` | KRAS G12D | `P01_1205` | `7RPZ` | 476.5 | 2.86 | 3.64 | +0.883 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CC(C)N1CCN(c2nc(N)nc3c(C(N)=O)c(-c4cc(F)cc5cccc(F)c45)ccc23)CC1` |
| `P01_05` | KRAS G12D | `P01_0218` | `7RPZ` | 454.5 | 3.03 | 3.25 | +0.875 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2nc(N)nc3c(CO)c(-c4cc(F)cc5ccc(F)c(F)c45)ncc23)CC1` |
| `P01_06` | KRAS G12D | `P01_0367` | `7RPZ` | 455.5 | 3.21 | 2.43 | +0.791 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2nc(N)nc3c(C(N)=O)c(-c4cc(F)cc5scc(F)c45)ncc23)CC1` |
| `P02_01` | TP53 Y220C | `P02_0381` | `9S9O` | 416.5 | 2.43 | 2.38 | +3.075 | `7CN1` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(C(=O)c2ccc3c(c2)c2ccc(-c4ccncc4)cc2n3CCF)CC1` |
| `P02_02` | TP53 Y220C | `P02_0476` | `9S9O` | 388.5 | 2.57 | 3.70 | +2.807 | `7CN1` | Suzuki-Miyaura -> Reductive amination | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CCn1c2ccc(CN3CCC(O)CC3)cc2c2ccc(-c3cc(C)co3)cc21` |
| `P02_03` | TP53 Y220C | `P02_0411` | `9S9O` | 395.4 | 2.38 | 1.65 | +2.683 | `5VCC` | Suzuki-Miyaura -> Reductive amination | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `FC(F)(F)Cn1c2ccc(CN3CCC3)cc2c2ccc(-c3ccncc3)cc21` |
| `P02_04` | TP53 Y220C | `P02_0632` | `9S9O` | 406.5 | 2.90 | 1.76 | +2.267 | `5VCC` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1coc(-c2ccc3c4cc(C(=O)N5CC(C)(O)C5)ccc4n(CCF)c3c2)c1` |
| `P02_05` | TP53 Y220C | `P02_0010` | `9S9O` | 439.5 | 2.84 | 2.05 | +1.771 | `5VCC` | Suzuki-Miyaura -> Reductive amination | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CC(F)(F)n1c2ccc(CN3CCC(O)CC3)cc2c2ccc(-c3cc(F)ccn3)cc21` |
| `P02_06` | TP53 Y220C | `P02_0145` | `9S9O` | 408.5 | 2.83 | 1.05 | +1.636 | `7CN1` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1csc(-c2ccc3c4cc(C(=O)N5CCOC5)ccc4n(CCF)c3c2)c1` |
| `P03_01` | KRAS G12V / G12R | `P03_0582` | `8AZZ` | 485.4 | 3.16 | 3.25 | +1.940 | `5VCC` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2nc(N)nc3c(C(N)=O)c(-c4cc(F)c(F)c5cc(F)cc(F)c45)ncc23)CC1` |
| `P03_02` | KRAS G12V / G12R | `P03_0577` | `8AZZ` | 472.4 | 3.14 | 3.88 | +1.895 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2nc(N)nc3c(CO)c(-c4cc(F)c(F)c5cc(F)cc(F)c45)ncc23)CC1` |
| `P03_03` | KRAS G12V / G12R | `P03_0509` | `8AZZ` | 399.4 | 2.15 | 0.36 | +1.042 | `9O0N` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(C(=O)c2cc(-c3ccc(C(F)(F)F)cc3)c3ccccc3n2)CC1` |
| `P03_04` | KRAS G12V / G12R | `P03_0598` | `8AZZ` | 428.4 | 3.23 | 1.98 | +0.909 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Nc1nc(N2CCOCC2)c2cnc(-c3cc(F)c(F)c4cncc(F)c34)c(O)c2n1` |
| `P03_05` | KRAS G12V / G12R | `P03_0584` | `8AZZ` | 503.5 | 3.25 | 4.14 | +0.834 | `9O0N` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2nc(OCCO)nc3c(F)c(-c4cc(F)c(F)c5cc(F)cc(O)c45)ncc23)CC1` |
| `P03_06` | KRAS G12V / G12R | `P03_0556` | `8AZZ` | 458.4 | 3.28 | 2.83 | +0.379 | `5VCC` | Suzuki-Miyaura -> SNAr | 1/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `NC(=O)c1cc(F)cc2c(F)c(F)cc(-c3ncc4c(N5CC(O)C5)nc(N)nc4c3F)c12` |
| `P04_01` | EGFR C797S | `P04_0359` | `9D3W` | 399.4 | 2.41 | 1.12 | +3.206 | `7CN1` | Suzuki-Miyaura -> Reductive amination | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COC1CCN(Cc2cccc3c(-c4ccc(OC(F)F)cc4)ncnc23)CC1` |
| `P04_02` | EGFR C797S | `P04_0363` | `9D3W` | 398.4 | 2.32 | 0.40 | +0.994 | `4WKQ` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(C(=O)c2cccc3c(-c4ccc(OC(F)F)cc4)ncnc23)CC1` |
| `P04_03` | EGFR C797S | `P04_0306` | `9D3W` | 373.5 | 2.34 | 0.95 | +0.551 | `4WKQ` | Suzuki-Miyaura -> Ether | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `c1ccc2oc(-c3ncnc4c(OCCN5CCCCC5)cccc34)cc2c1` |
| `P04_04` | EGFR C797S | `P04_0806` | `9D3W` | 357.4 | 2.64 | 0.71 | +0.529 | `4WKQ` | Suzuki-Miyaura -> SNAr | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COc1ccc(-c2cnc3c(N4CC(C)(O)C4)ccc(F)c3n2)cc1F` |
| `P04_05` | EGFR C797S | `P04_0168` | `9D3W` | 366.4 | 2.27 | 0.10 | +0.501 | `4WKQ` | Suzuki-Miyaura -> Buchwald-Hartwig | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CCN1CCN(c2cccc3c(-c4ccc(F)c(OC)c4)ncnc23)CC1` |
| `P04_06` | EGFR C797S | `P04_0287` | `9D3W` | 372.4 | 2.76 | 1.26 | +0.484 | `4WKQ` | Suzuki-Miyaura -> Reductive amination | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1ccc(-c2cnc3c(CN4CCC(F)(F)CC4)ccc(F)c3n2)cn1` |
| `P05_01` | IDH1 R132H | `P05_0535` | `4UMX` | 391.5 | 2.59 | 0.05 | +1.616 | `7CN1` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1nc2cc(C(=O)N3CCOCC3)cc(-c3ccc(C4COC4)cc3)c2n1C` |
| `P05_02` | IDH1 R132H | `P05_0127` | `4UMX` | 360.5 | 2.34 | 0.59 | +1.361 | `5VCC` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1oc2c(-c3ccc(C#N)cc3)cccc2c1OCCN1CCCCC1` |
| `P05_03` | IDH1 R132H | `P05_0134` | `4UMX` | 365.4 | 2.30 | 1.79 | +1.104 | `5VCC` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COc1ccc(-c2cc(C(=O)N3CCOCC3)cc3nc(C)n(C)c23)cc1` |
| `P05_04` | IDH1 R132H | `P05_0470` | `4UMX` | 396.5 | 2.50 | 2.09 | +1.056 | `5VCC` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COc1cc(F)cc(-c2cc(C(=O)N3CCN(C)CC3)cc3nc(C)n(C)c23)c1` |
| `P05_05` | IDH1 R132H | `P05_0120` | `4UMX` | 374.5 | 2.45 | 0.70 | +0.975 | `1T09` | Suzuki-Miyaura -> Ether | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1nc2cc(OCCN3CCCCC3)cc(-c3ccc(C#N)cc3)c2n1C` |
| `P05_06` | IDH1 R132H | `P05_0403` | `4UMX` | 400.5 | 2.48 | 2.32 | +0.936 | `5VCC` | Suzuki-Miyaura -> Ether | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1nc2cc(OCCN3CCCCC3)cc(-c3ccc4ncccc4c3)c2n1C` |
| `P06_01` | PI3K alpha H1047R | `P06_0617` | `8TSA` | 356.4 | 2.65 | 0.08 | +1.732 | `7CN1` | Suzuki-Miyaura -> SNAr | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1C(=O)Cc2c(-c3cc(F)cc(CO)c3)cc(N3CCOCC3)cc21` |
| `P06_02` | PI3K alpha H1047R | `P06_0682` | `8TSA` | 350.4 | 2.65 | 0.29 | +1.627 | `5VCC` | Suzuki-Miyaura -> SNAr | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `O=C1Cc2cc(-c3ccc4c(c3)CCO4)c(N3CCC(O)CC3)cc2N1` |
| `P06_03` | PI3K alpha H1047R | `P06_0422` | `8TSA` | 393.4 | 2.80 | 1.39 | +1.530 | `5VCC` | Suzuki-Miyaura -> Buchwald-Hartwig | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1C(=O)Cc2c(-c3ccc4ncccc4c3)cc(N3CCC(F)(F)CC3)cc21` |
| `P06_04` | PI3K alpha H1047R | `P06_0586` | `8TSA` | 364.4 | 2.69 | 1.34 | +1.241 | `7CN1` | Suzuki-Miyaura -> SNAr | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `O=C1Cc2cc(-c3ccc(C4(O)CC4)cc3)c(N3CCC(O)CC3)cc2N1` |
| `P06_05` | PI3K alpha H1047R | `P06_0034` | `8TSA` | 364.3 | 2.82 | 0.15 | +1.210 | `5VCC` | Suzuki-Miyaura -> Buchwald-Hartwig | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `O=C1Cc2cc(-c3cc(F)cc(F)c3)c(N3CCC(F)(F)CC3)cc2N1` |
| `P06_06` | PI3K alpha H1047R | `P06_0607` | `8TSA` | 381.5 | 2.65 | 1.27 | +0.778 | `5VCC` | Suzuki-Miyaura -> SNAr | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `O=C1Cc2cc(-c3cc(F)cc(CO)c3)c(N3CCN(C4CC4)CC3)cc2N1` |
| `P07_01` | PARP1 / PARP2 | `P07_0475` | `7KK4` | 405.5 | 2.54 | 4.74 | +2.997 | `4TVJ` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(C(=O)c2cc(-c3cc(C4CC4)ccc3F)cc3cc[nH]c(=O)c23)CC1` |
| `P07_02` | PARP1 / PARP2 | `P07_0499` | `7KK4` | 430.5 | 2.55 | 1.67 | +2.401 | `4TVJ` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `O=C(c1cc2c(=O)[nH]ncc2cc1-c1ccc(OC2CC2)cc1)N1CCN(C2CC2)CC1` |
| `P07_03` | PARP1 / PARP2 | `P07_0589` | `7KK4` | 413.4 | 2.46 | 2.46 | +1.161 | `4TVJ` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(C(=O)c2cc(-c3ccc(OC(F)F)cc3)cc3cc[nH]c(=O)c23)CC1` |
| `P07_04` | PARP1 / PARP2 | `P07_0116` | `7KK4` | 386.5 | 2.42 | 4.54 | +1.097 | `5VCC` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CCN1CCN(C(=O)c2cc(-c3ccc(C#N)cc3)cc3cc[nH]c(=O)c23)CC1` |
| `P07_05` | PARP1 / PARP2 | `P07_0320` | `7KK4` | 428.4 | 2.49 | 0.47 | +1.000 | `5VCC` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CCN1CCN(C(=O)c2cc3c(=O)[nH]ncc3cc2-c2ccc(OC(F)F)cc2)CC1` |
| `P07_06` | PARP1 / PARP2 | `P07_0313` | `7KK4` | 387.4 | 2.49 | 0.54 | +0.964 | `4TVJ` | Suzuki-Miyaura -> Reductive amination | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `O=c1[nH]ncc2cc(-c3ccc(OC(F)F)cc3)c(CN3CCOCC3)cc12` |
| `P08_01` | BRAF V600E | `P08_0479` | `4XV3` | 355.4 | 2.41 | 0.28 | +0.689 | `4E26` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COc1cc(F)cc(-c2cc3nc(OCCN4CCCC4)ccc3[nH]2)c1` |
| `P08_02` | BRAF V600E | `P08_1625` | `4XV3` | 379.5 | 2.56 | 2.47 | +0.616 | `4E26` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `c1cc2c(cc1-c1cc3nc(OCCN4CCOCC4)ccc3[nH]1)CCCO2` |
| `P08_03` | BRAF V600E | `P08_1616` | `4XV3` | 400.4 | 2.82 | 1.60 | +0.471 | `5VCC` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `N#Cc1cc(-c2cc3nc(OCCN4CCC(F)(F)CC4)ccc3[nH]2)ccc1F` |
| `P08_04` | BRAF V600E | `P08_1602` | `4XV3` | 363.5 | 2.76 | 2.75 | +0.451 | `5VCC` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CC1(C)CN(CCOc2ccc3[nH]c(-c4ccc5c(c4)OCC5)cc3n2)C1` |
| `P08_05` | BRAF V600E | `P08_0034` | `4XV3` | 359.4 | 2.46 | 2.36 | +0.439 | `5VCC` | Suzuki-Miyaura -> Ether | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Fc1cc(F)cc(-c2c[nH]c3ncc(OCCN4CCOCC4)cc23)c1` |
| `P08_06` | BRAF V600E | `P08_1663` | `4XV3` | 389.4 | 2.84 | 1.78 | +0.421 | `4E26` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CC1(C)CN(CCOc2ccc3[nH]c(-c4ccc(C(F)F)c(F)c4)cc3n2)C1` |
| `P09_01` | ALK G1202R | `P09_1661` | `ALKR` | 381.5 | 2.72 | 4.02 | +1.752 | `7CN1` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1c(-c2ccc3c(c2)OC(C)(C)C3)cc(OCCN2CCCCC2)nc1N` |
| `P09_02` | ALK G1202R | `P09_1683` | `ALKR` | 402.5 | 2.93 | 0.58 | +1.387 | `7R7K` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1c(-c2ccc(C3CCC3)nc2)cc(OCCN2CCC(F)(F)CC2)nc1N` |
| `P09_03` | ALK G1202R | `P09_1429` | `ALKR` | 351.5 | 2.24 | 1.98 | +1.121 | `7R7K` | Suzuki-Miyaura -> Ether | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Nc1nc(OCCN2CCCCC2)ccc1-c1ccc(C2CCC2)cc1` |
| `P09_04` | ALK G1202R | `P09_1410` | `ALKR` | 365.4 | 2.51 | 0.42 | +0.870 | `5VCC` | Suzuki-Miyaura -> Ether | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CC1(C)CN(CCOc2ccc(-c3ccc(C(F)(F)F)cc3)c(N)n2)C1` |
| `P09_05` | ALK G1202R | `P09_1634` | `ALKR` | 403.5 | 2.86 | 4.50 | +0.646 | `7R7K` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1c(-c2ccc3c(c2)CCCO3)cc(OCCN2CCC(F)(F)CC2)nc1N` |
| `P09_06` | ALK G1202R | `P09_1086` | `ALKR` | 351.5 | 3.30 | 0.29 | +0.582 | `7R7K` | Suzuki-Miyaura -> SNAr | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1c(-c2ccc3c(c2)CCO3)cc(N2CCC3(CC2)COC3)nc1N` |
| `P10_01` | BCR-ABL T315I | `P10_0769` | `5MO4` | 391.4 | 2.54 | 2.21 | +0.788 | `2PL0` | Suzuki-Miyaura -> SNAr | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `OCC1CCN(c2cc(OC(F)F)c(F)cc2-c2ccc3c(c2)CCC3)CC1` |
| `P10_02` | BCR-ABL T315I | `P10_0510` | `5MO4` | 379.4 | 2.40 | 1.84 | +0.749 | `2PL0` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1ccc(-c2cc(F)c(OC(F)F)cc2C(=O)N2CCN(C)CC2)cn1` |
| `P10_03` | BCR-ABL T315I | `P10_0589` | `5MO4` | 366.5 | 2.37 | 0.54 | +0.481 | `7CN1` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1nc(-c2ccc(C3(O)CC3)cc2)ccc1C(=O)N1CCC(CO)CC1` |
| `P10_04` | BCR-ABL T315I | `P10_0917` | `5MO4` | 349.5 | 2.44 | 0.30 | +0.472 | `2PL0` | Suzuki-Miyaura -> SNAr | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cc1nc(-c2ccc3c(c2)OCCC3)ccc1N1CCN(C2CC2)CC1` |
| `P10_05` | BCR-ABL T315I | `P10_0172` | `5MO4` | 413.4 | 2.35 | 4.34 | +0.435 | `5VCC` | Suzuki-Miyaura -> Ether | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COc1cc(-c2cc(F)c(OC(F)F)cc2OCCN2CCCCC2)ccc1F` |
| `P10_06` | BCR-ABL T315I | `P10_0540` | `5MO4` | 393.4 | 2.61 | 3.17 | +0.291 | `2PL0` | Suzuki-Miyaura -> SNAr | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `OC1CCN(c2cc(OC(F)F)c(F)cc2-c2ccc(C3COC3)cc2)CC1` |
| `P11_01` | BTK C481S / L528W | `P11_0037` | `8FLN` | 373.4 | 2.89 | 3.50 | +0.420 | `4WKQ` | Suzuki-Miyaura -> Reductive amination | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COC1CCN(Cc2c(N)ncc3c(-c4cc(F)cc(F)c4)cnn23)CC1` |
| `P11_02` | BTK C481S / L528W | `P11_0387` | `8FLN` | 358.4 | 2.61 | 2.45 | +0.394 | `3SXR` | Suzuki-Miyaura -> Buchwald-Hartwig | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CN1CCN(c2c(N)ncc3c(-c4ccc5ccccc5c4)cnn23)CC1` |
| `P11_03` | BTK C481S / L528W | `P11_0124` | `8FLN` | 345.4 | 2.46 | 0.39 | +0.347 | `3SXR` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `N#Cc1ccc(-c2cc(C(=O)N3CCCCC3)c3[nH]c(N)nc3c2)cc1` |
| `P11_04` | BTK C481S / L528W | `P11_0378` | `8FLN` | 343.4 | 2.56 | 0.12 | +0.345 | `TEC` | Suzuki-Miyaura -> SNAr | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Nc1ncc2c(-c3ccc4ccccc4c3)cnn2c1N1CCCCC1` |
| `P11_05` | BTK C481S / L528W | `P11_0304` | `8FLN` | 390.4 | 2.75 | 3.77 | +0.237 | `3SXR` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CCN1CCN(C(=O)c2c(N)ncc3c(-c4cc5ccccc5o4)cnn23)CC1` |
| `P11_06` | BTK C481S / L528W | `P11_0681` | `8FLN` | 399.4 | 2.92 | 0.75 | +0.236 | `TEC` | Suzuki-Miyaura -> Amide | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `N#Cc1ccc(-c2cc(C(=O)N3CCC(F)(F)CC3)c3[nH]c(N)nc3c2)cc1F` |
| `P12_01` | WRN helicase | `P12_0382` | `8PFO` | 347.5 | 2.28 | 4.65 | +2.308 | `5VCC` | Suzuki-Miyaura -> SNAr | 3/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CCN1CCN(c2cc(-c3ccc4ccccc4c3)cc(=O)n2C)CC1` |
| `P12_02` | WRN helicase | `P12_0298` | `8PFO` | 354.4 | 2.57 | 3.32 | +1.876 | `5VCC` | Suzuki-Miyaura -> Ether | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cn1c(OCCN2CCOCC2)cc(-c2cc3ccccc3o2)cc1=O` |
| `P12_03` | WRN helicase | `P12_0692` | `8PFO` | 376.5 | 2.56 | 3.30 | +1.851 | `5VCC` | Suzuki-Miyaura -> SNAr | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COc1cnc2cc(-c3ccc4c(c3)CCO4)cc(N3CCN(C)CC3)c2n1` |
| `P12_04` | WRN helicase | `P12_0342` | `8PFO` | 389.5 | 2.53 | 1.59 | +1.524 | `5VCC` | Suzuki-Miyaura -> SNAr | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `COc1cnc2cc(-c3ccc(C4CC4)cc3)cc(N3CCC(OC)CC3)c2n1` |
| `P12_05` | WRN helicase | `P12_0742` | `8PFO` | 376.4 | 2.51 | 1.08 | +1.202 | `5VCC` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `Cn1c(C(=O)N2CCC(CO)CC2)cc(-c2ccc(C(F)F)cc2)cc1=O` |
| `P12_06` | WRN helicase | `P12_0410` | `8PFO` | 376.5 | 2.34 | 1.16 | +1.130 | `5VCC` | Suzuki-Miyaura -> Amide | 2/3 cataloged BBs; 0 PubChem / 0 Patent / 0 ChEMBL>=75% | `CCN1CCN(C(=O)c2cc(-c3ccc4ncccc4c3)cc(=O)n2C)CC1` |

## 4. Offline 3D Inspection Station and Atom Correspondence

Open `physical/station.html` directly from disk in any modern WebGL2 or Canvas 2D browser (no server or network connection required; Content-Security-Policy blocks external requests). Select a panel (`P01` to `P12`) and lead on the left, then choose the primary complex for explicit-water dynamics or any wild-type/safety comparison structure for its static pose and hydrated flexible-water trajectory. Use the water-model selector beside the time slider to compare rigid TIP3P and flexible harmonic water at the same frame. The right column displays medicinal-chemistry descriptors, energy-component breakdowns, 49-crystal cross-validation plots, and the two-step synthetic reaction tree. The download bar exports the full complex PDB, full complex V3000 SDF, and ligand-only V3000 SDF (`physical/*.sdf` for the 72 primary poses and `physical/ligands/*.sdf` for the 300 comparison poses). The viewer stores lossless integer coordinate differences (`0.001 A`) between successive frames.

Use [`results/static_contacts.csv`](results/static_contacts.csv) to locate all 488 static receptor-ligand hydrogen bonds in the exported PDB and V3000 coordinates. Columns `exchange_D`, `exchange_H`, and `exchange_A` list one-based exported PDB and V3000 atom serials (`focused = 1` marks the 15 targeted site contacts; for `P04_01` in `9D3W`, exported serials `(1627, 1632, 4892)` give an H-to-acceptor distance of `2.232 A`). `tests/verify_structures_and_routes.py` recomputes every distance and angle directly from the exported PDB coordinates.

## 5. Biophysical Energy Model, 49-Crystal Calibration, Margin Contrasts, and Negative Controls

The [crystal index](inputs/crystals/index.json) covers 89 X-ray structures (`1.02 to 2.96 A`), one cryo-EM channel pore (`7CN1` hERG, `3.70 A`), and one AlphaFold DB kinase-domain model (`TEC`, `AF-P42680-F1` residues 355 onward). In `5VCC` CYP3A4 (four porphyrin nitrogens and `Cys442` coordinated to heme `Fe`), the distal heme-normal reference `R = (-16.618112, -27.628205, -10.431292) A` and iron center `F = (-22.576, -26.230, -11.423) A` define the access-channel center `S = 0.35 R + 0.65 (F + (5.1, -6.9, -0.4) A) = (-17.175739, -31.204372, -11.335902) A` between `Phe304` and `Arg212`; all 72 `5VCC` poses keep their heavy-atom centroid within `4.145 A` of `S` and maintain static nearest H-bearing ligand C to `Fe` distance `>= 4.509 A`. In `4WKQ` EGFR, oxidized `CSX797` is converted to reduced thiol `Cys797` preserving peptide links to `Gly796` and `Leu798`.

All atomic coordinates are represented at `0.001 A` precision with explicit hydrogens and Gasteiger-Marsili partial charges. Local induced-fit relaxation regularizes consecutive four-atom quartets around aromatic rings (`Phe, Tyr, His, Trp`; `k = 240 kcal/mol/A^6` static, `55` dynamic) and peptide `X-C-N-Y` bonds (`k = 120` static, `27.5` dynamic) via signed-volume restraints `0.5 k V^2`, subtracting bound-minus-apo peptide planarity differences before scoring receptor deformation. Across all 372 complexes ([`results/stereochemistry.json`](results/stereochemistry.json), [`results/exchange_check.json`](results/exchange_check.json), [`results/surface.json`](results/surface.json)), maximum static aromatic torsion is `4.745 deg` (gate `< 5.0 deg`), maximum typed heavy-atom bond deviation is `0.0693 A` (gate `< 0.12 A`), maximum static `CA-C-N-CA` and `O-C-N-CA` deviations are `8.044` and `7.051 deg` (gate `< 10.0 deg`), nonbonded steric clashes equal `0` across `14,933,930,382` eligible atom pairs (`vdW sum - 0.348 A` export guard), and buried isolated ligand Shrake-Rupley SASA is `>= 50.14%` (`1.4 A` water probe).

At salinity `s` (`150 to 500 mM` NaCl), the physical free-energy score `G(x, s)` combines internal-dielectric-4 Coulomb electrostatics, `10 A` Onufriev-Bashford-Case (`OBC-II`) generalized Born cross- and self-desolvation (`solvent dielectric 78.5`, Debye-Huckel screening `kappa = 0.329 sqrt(I)`), `8 A` Lennard-Jones 6-12 dispersion and repulsion, directional neutral and charged H-bonds, ion pairs, nonpolar Shrake-Rupley burial, MMFF94s ligand conformational strain relative to the unbound global minimum, and receptor pocket deformation. Cross-validation against `49` experimental `RT ln(K)` crystal complexes (`298.15 K`, [`results/fit.json`](results/fit.json), [`results/validation.json`](results/validation.json)) across five calibration families (`K, T, P, E, A`) yields:

| Calibration Slice or Holdout Protocol | Complexes | Pearson r | Holdout RMSE (kcal/mol) |
|---|---:|---:|---:|
| KRAS Switch-II family (K, LOO structure holdout) | 12 | 0.8592 | 1.0817 |
| TP53 Y220C cavity family (T, LOO structure holdout) | 10 | 0.8370 | 0.7534 |
| PARP1 catalytic family (P, LOO structure holdout) | 16 | 0.8941 | 0.5761 |
| EGFR kinase family (E, LOO structure holdout) | 8 | 0.8453 | 0.7741 |
| ALK kinase family (A, LOO structure holdout) | 3 | 0.9595 | 0.2487 |
| Pooled nested LOO structure holdout (primary error scale) | 49 | 0.9388 | 0.7826 |
| Pooled nested LLO whole-ligand holdout | 49 | 0.8707 | 1.1496 |
| Equal-weight ensemble sensitivity, LOO structure holdout | 49 | 0.9354 | 0.8079 |
| Equal-weight ensemble sensitivity, LLO whole-ligand holdout | 49 | 0.9301 | 0.8430 |

The panel summary below reports leads exceeding the `0.7826 kcal/mol` LOO holdout RMSE at `150 mM`, the top panel lead and worst-control margin, the limiting target/control pair, and the largest favorable (`Gain`) and unfavorable (`Cost`) component differences (control minus target, `kcal/mol`; [`results/contrast.csv`](results/contrast.csv), [`results/energies.csv`](results/energies.csv)):

| Panel | Above RMSE | Best Lead | Best Margin (150 mM) | Limiting Target / Control | Top Gain | Top Cost |
|---|---:|---|---:|---|---:|---:|
| P01 | 6 / 6 | `P01_01` | +1.8106 | `9U8J / 5VCC` | Coulomb +19.3256 | GB_cross -18.2217 |
| P02 | 6 / 6 | `P02_01` | +3.0748 | `6GGB / 7CN1` | Coulomb +4.5937 | GB_cross -4.3045 |
| P03 | 5 / 6 | `P03_01` | +1.9400 | `9XBZ / 5VCC` | Coulomb +5.9152 | GB_cross -5.6647 |
| P04 | 2 / 6 | `P04_01` | +3.2056 | `9D3W / 7CN1` | receptor +3.3929 | GB_cross -0.9763 |
| P05 | 6 / 6 | `P05_01` | +1.6161 | `4UMX / 7CN1` | receptor +2.1587 | dispersion -1.7472 |
| P06 | 5 / 6 | `P06_01` | +1.7318 | `8TSA / 7CN1` | receptor +1.1232 | Coulomb -0.5162 |
| P07 | 6 / 6 | `P07_01` | +2.9966 | `7KK4 / 4TVJ` | receptor +2.5040 | dispersion -0.5913 |
| P08 | 0 / 6 | `P08_01` | +0.6890 | `6P3D / 4E26` | dispersion +1.4088 | GB_cross -1.1745 |
| P09 | 4 / 6 | `P09_01` | +1.7525 | `ALKR / 7CN1` | Coulomb +3.3240 | GB_cross -3.2247 |
| P10 | 1 / 6 | `P10_01` | +0.7880 | `3K5V / 2PL0` | dispersion +1.3637 | GB_cross -1.0154 |
| P11 | 0 / 6 | `P11_01` | +0.4200 | `L528W / 4WKQ` | GB_cross +1.3684 | Coulomb -1.5374 |
| P12 | 6 / 6 | `P12_01` | +2.3080 | `8PFO / 5VCC` | receptor +2.5562 | GB_cross -1.2797 |

Retained negative controls and sensitivity boundaries:

- Whole-ligand holdout on GDP-bound KRAS preserves the wild-type minus G12D sign for `BI-2865` (`-0.858` vs experimental `-0.909 kcal/mol`) but inverts the sign for `MRTX1133` (`+1.769` vs experimental `-1.100 kcal/mol`; [`results/validation.json`](results/validation.json)).
- Substituting apo GDP-only `KRAS G12R` (`4QL3`) for holo Switch-II-open `9XBZ` shifts the six `P03` G12R stress margins to `-2.310 through +0.001 kcal/mol` (`G12R_stress_margin` in [`results/leads.csv`](results/leads.csv)). Setting the receptor deformation weight to zero at fixed poses leaves `29 / 72` leads positive across all eight salinities.
- Peak margins in `P08 BRAF` (`+0.6890 kcal/mol`, `6P3D vs 4E26`) and `P11 BTK` (`+0.4200 kcal/mol`, `L528W vs 4WKQ`) lie below the `0.7826 kcal/mol` LOO RMSE scale due to generalized Born desolvation and `4WKQ` directional H-bond competition.
- In `P07 PARP1`, two-state `pH 6.4` vs `pH 7.4` protonation rescoring against a common relaxed `7KK4` pocket ([`results/partition/`](results/partition)) yields neutral-minus-charged differences of `+0.3819` (`P07_02`) and `+0.1723 kcal/mol` (`P07_05`), apparent association ratios `0.356 to 1.379` (`> 1` for `5 / 6` leads), and equal-neutral-activity bound-pool ratios `1.43 to 8.99`.
- Adding neutral tertiary-amine N acceptors preserves `576 / 576` positive salt margins ([`results/amine_contacts.json`](results/amine_contacts.json)); omitting Fe-coordinated porphyrin N acceptors in `5VCC` alters only `P08_05` (`+0.4393 -> +0.6471 kcal/mol`; [`results/heme_contacts.json`](results/heme_contacts.json)).

## 6. Explicit-Water Pocket Dynamics and Independent OpenMM 8.6 Validation

Every complex is hydrated with `48` explicit pocket water molecules (`physical/trajectories/rigid/`, `physical/trajectories/flexible/`, `physical/trajectories/comparisons/`, [`results/solvent.csv`](results/solvent.csv)) and evolved across all residues intersecting the `5.5 A` pocket shell, atoms within `8.0 A`, the full ligand, and all `48` waters (`0.5 fs` step, `64 fs` velocity-rescaled warmup at `310 K`, `128 fs` unthermostatted window across `64` samples and `33` saved frames). Primary trajectories maintain mean temperatures `292.74 to 329.81 K`, mean ligand heavy-atom RMSD `0.209 to 0.470 A` (rigid `TIP3P`) and `0.226 to 0.489 A` (flexible harmonic water, `k_OH = 900 kcal/mol/A^2`, `k_HOH = 110 kcal/mol/rad^2`), `100%` retention of the four nearest pocket residues within `4.5 A`, and distinct-H water bridges in `62 / 72` primary flexible-water runs (`227 / 300` comparison runs). Across `2,376` saved `5VCC` dynamic frames, `66 / 72` leads remain `>= 4.50 A` from heme `Fe` across every frame, while six trajectories (`P03_02, P03_05, P03_06, P04_06, P10_03, P12_03`) transiently sample `4.286 to 4.468 A`. In `P04 EGFR`, `P04_04` retains `Ser797 OG` H-bonds across `70.31%` of flexible-water samples versus `0%` in `P04_01`.

For fully independent external force-field verification without custom scoring code, [`openmm_pan_oncology_validation.ipynb`](openmm_pan_oncology_validation.ipynb) embeds all 72 primary complexes and residue templates and runs periodic-box `OpenMM 8.6` simulations (`Amber ff14SB + GAFF 2.11 + TIP3P`, `150 mM` NaCl, Ewald electrostatics, crystallographic `Mg2+/Zn2+` coordination springs, `310 K` Langevin middle integrator, `1 bar` Monte Carlo barostat; [`results/openmm.json`](results/openmm.json)).

## 7. Multi-Layer Cryptographic Provenance Watermarks (`LicenseRef-AS-HAM-1.0`)

1. Legal and EU DSM Art. 4(3) reservation: governed from commit zero by `LicenseRef-AS-HAM-1.0` ([LICENSE](LICENSE), [NOTICE](NOTICE), [CITATION.cff](CITATION.cff)) and W3C TDM Reservation Protocol manifests ([tdmrep.json](tdmrep.json), [.well-known/tdmrep.json](.well-known/tdmrep.json)).
2. Coordinate-level CMI seals (`17 U.S.C. 1202`): all `372` `.pdb` complexes carry deterministic `REMARK 999 AS-SEAL-SHA256` headers and all `744` `V3000 .sdf` files (`372` complexes + `72` primary ligands + `300` comparison ligands) carry `>  <AS_PROVENANCE_RIGHTS>` and `>  <AS_PROVENANCE_SEAL_SHA256>` properties cryptographically bound to the `0.001 A` coordinate block (`0.000 A` coordinate shift), including inside `openmm_pan_oncology_validation.ipynb`.
3. Viewer and Master Merkle ledger: `physical/station.html` and `physical/methods.html` embed `AS-PROVENANCE-JSONLD` metadata blocks carrying the master SHA-256 Merkle root committed in [PROVENANCE_MERKLE_LEDGER.json](PROVENANCE_MERKLE_LEDGER.json).

## 8. Standalone Reproducible Verification Commands

From the repository root in PowerShell, the standard-library release, provenance Merkle, coordinate/H-bond, notebook byte-parity, and zero-leak audits run offline without third-party Python packages:

```powershell
$env:OMP_NUM_THREADS="2"
$env:OPENBLAS_NUM_THREADS="2"
$env:OPENMM_CPU_THREADS="2"
python -I -u -B tests/verify_release.py
python -I -u -B tests/verify_structures_and_routes.py
python -I -u -B tests/verify_station_and_notebook.py
python -I -u -B tests/verify_zero_ip_leak.py
```

When `numpy`, `scipy`, `rdkit`, and `playwright` are installed in the active Python interpreter (see [requirements.txt](requirements.txt); keep virtual environments outside the repository tree), `tests/verify_structures_and_routes.py` and `tests/verify_station_and_notebook.py` automatically execute full RDKit two-step coupling closure, V3000 valence checks, cKDTree 372-complex zero-clash verification, and headless Chromium WebGL2/Canvas 2D browser verification.
