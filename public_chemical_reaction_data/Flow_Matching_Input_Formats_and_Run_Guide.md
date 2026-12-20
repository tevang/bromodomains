# Electron Flow Matching (FlowER) and Arrow Flow Matching (AFM): input formats, requirements and how to run

Prepared 16 Nov 2026 for the bromodomain test set; updated 17 Nov 2026 after the Arrow Flow Matching code arrived (sections 0, 1, 4, 5.2, 5.5, 5.6). Everything below was checked against the code, data files and manuscripts that were actually read; items that could not be verified are marked **[not verified]**.

## 0. Status at a glance

| Item | Status |
|---|---|
| Electron Flow Matching (EFM, "FlowER") | Installed from GitHub; runs on CPU. Developer example and a bromodomain dataset both ran. |
| Arrow Flow Matching (AFM) | Code received (`/home2/thomas/Documents/ArrowFlowMatching`, HEAD `b74ee9d`) and run on CPU in a copy (session workspace); the original folder was not changed. **The repository ships no trained checkpoint and needs GPUs + SLURM.** The Hercules GPU is unusable at present (NVML driver/library mismatch), so a nano AFM (1.27 M parameters) was trained on CPU on 50,000 training steps for 6 epochs (135 min). Training, step prediction, the repository's own `eval.py` protocol and a mechanism search all run on the bromodomain data; results are in section 5.5. They test the pipeline and a minimal model; they are **not** a benchmark of the published AFM. |
| Shared data format | AFM uses the released FlowER mechanistic dataset unchanged (manuscript App. K.1), so one input format serves both models. |

## 1. Sources

| What | Where |
|---|---|
| EFM paper | Joung, Fong, Casetti, Liles, Dassanayake, Coley. Nature 645, 115-123 (2025), doi 10.1038/s41586-025-09426-9 (local PDF `2025Joung - Electron flow matching ...pdf`) |
| EFM code | https://github.com/FongMunHong/FlowER (cloned HEAD `d0a54aa`; tags `1.0.0`, `2.0.0`; README says tag `2.0.0` is the version published in Nature, `main` uses the new-data checkpoint) |
| EFM data + checkpoint | Figshare doi 10.6084/m9.figshare.32513667: `data.zip` (127,778,298 B, md5 3a6af31b22a9a0a09db677249e2ec79e), `checkpoints.zip` (179,207,131 B, md5 d088ce71201b9e635c8af4ff4d018eb6). Both md5 sums verified after download. |
| Dataset generator | https://github.com/jfjoung/Mechanistic_dataset (turns overall reactions into atom-mapped elementary steps with templates) |
| AFM manuscript | `Arrow_Flow_Matching_Conf_paper.pdf`, "Arrow Flow Matching for Reaction Mechanisms", anonymous, 59 pages |
| AFM code | `/home2/thomas/Documents/ArrowFlowMatching` (remote `github.com/mlnpapez/ArrowFlowMatching`, HEAD `b74ee9d`); the older folder `.../Arrow_Flow_Matching/arrow-flow-matching-course` is a teaching simulator, not the model |

## 2. Electron Flow Matching (FlowER)

### 2.1 Model in one paragraph
A graph transformer (checkpoint args: `emb_dim` 256, 12 layers, 32 heads, FFN 2048, `sigma` 0.15, RBF 0-12 step 0.1; 16,261,178 parameters; trained 2,940,000 steps) predicts a vector field on the bond-electron (BE) matrix. At inference a noisy copy of the reactant BE matrix is integrated from t=0 to t=1 with `torchdiffeq` (`dopri5`, atol = rtol = 1e-4) and rounded to integers with a sum-preserving rounding (`iteround`-style) so electrons are conserved. One call predicts ONE elementary step; `beam_predict.py` chains steps into a mechanism graph.

### 2.2 Matrix and token conventions (from `utils/data_utils.py`)
- Atoms: every atom incl. every hydrogen is an explicit, atom-mapped node (`[H:12]`). Element vocabulary `ELEM_LIST` has 65 entries (PAD + 64 elements: H, He, Li, Be, B, C, N, O, F, Na, Mg, Al, Si, P, S, Cl, ... Pd ... Bi, V, Sm). An element outside this list raises a KeyError and the line is dropped.
- BE matrix B (N x N, symmetric): diagonal = lone-pair electrons of the atom (valence electrons - formal charge - sum of bond orders - H count), off-diagonal = bond order. Aromatic rings are Kekulized before the matrix is built. Stereochemistry is not encoded (`isomericSmiles=False` everywhere).
- Net electron count is conserved by construction; formal charges are recovered from the diagonal.
- Bond types supported by the parser: single, double, triple (+ aromatic via Kekulization). **Dative bonds raise `KeyError: BondType.DATIVE`**, so intermediates containing dative bonds (e.g. some Mg or Pd species written by RDKit) cannot be expanded further and that branch is dropped during beam search.

### 2.3 Input format 1: single elementary steps (train / val / test and `eval`)
One line per elementary step, no header:

`mapped_reactants>>mapped_products|sequence_idx`

- Both sides must carry the same set of atom-map numbers 1..N (a bijection). Spectators, bases, solvents and by-products are part of the reactant and product flasks.
- `sequence_idx` is an integer pathway id; steps of the same overall reaction share it (used by `sequence_evaluation.py`).
- Release statistics (counted from the files): train 1,933,750; val 21,723; test 218,997 lines.
- Example (from the FlowER README): `[Cl:1][S:2]([Cl:3])=[O:4].[Cl:5][C:6]1=[N:7]...>>[Cl:1][S:2]([Cl:3])([O-:4])[O:11]...|11831`
- The last step of every pathway is typically an identity step ("End of reaction").

### 2.4 Input format 2: mechanism search (`beam.txt`, `beam_predict.py`)
One line per case, **no atom maps**:

`reactant1.reactant2.reagent1...>>product1|product2|...`

- Everything present in the flask goes on the left, separated by dots, including acids, bases and solvents, written the way the training data writes them (ions such as `[K+]`, `[OH-]`, `[OH3+]`, `Cl`, `O=C([O-])[O-]`). The developer example is `O.Cl.[OH3+].CC(=O)CC(=O)C(F)(F)F.NNc1cccc(Br)c1>>Cc1cc(C(F)(F)F)n(-c2cccc(Br)c2)n1|Cc1cc(C(F)(F)F)nn1-c1cccc(Br)c1`.
- Expected products (right of `>>`, `|` separated) are optional (without `>>` the line is treated as reactants only). They are only used to decide success; stereo is stripped by the code. Give canonical SMILES of the organic product(s) only, not by-products.
- The code adds hydrogens (`AddHs`) and assigns map numbers 1..N in atom order, so you do not map anything yourself.
- Keep N (atoms incl. H) modest: cost grows roughly with N^2 per forward pass; our cases had 34-94 atoms.

### 2.5 Running
Environment (CPU, no root; GPU not required for search): Python 3.10; `torch==2.4.0` (CPU wheel from https://download.pytorch.org/whl/cpu), `numpy==1.26.4`, `torchdiffeq==0.2.4`, `rdkit==2024.3.3`, `iteround==1.0.4`, `networkx==3.3`, `matplotlib==3.9.1` (`requirements.txt`) plus `scipy`, `sympy`, `jinja2`, `filelock`, `fsspec` (not in `requirements.txt` but needed in a clean environment).

Layout the scripts expect (both zips unpack to a folder called `flower_new_dataset/`, so unzip them separately):
```
FlowER/data/flower_new_dataset/{train,val,test,beam}.txt
FlowER/checkpoints/flower_new_dataset/best_large_hyperparam/model.2940000_97.pt
```
Environment variables read by `settings.py` (no defaults for the first four, so the scripts crash without them):
`EMB_DIM=256 RBF_HIGH=12 RBF_GAP=0.1 SIGMA=0.15`, `DATA_NAME=flower_new_dataset`, `EXP_NAME=best_large_hyperparam`, `MODEL_NAME=model.2940000_97.pt`, `MODEL_PATH=<ckpt dir>/`, `RESULT_PATH=<out dir>/`, `TEST_FILE=<input file>`, `SCALE=1`, optional `SAMPLE_SIZE` (default 64//SCALE), `BEAM_SIZE` (5), `NBEST` (3), `MAX_DEPTH` (15), `CHUNK_SIZE` (50), `NUM_WORKERS`.

- Mechanism search: `python beam_predict.py` (works on CPU: it falls back to `cpu` when CUDA is absent).
- Single-step evaluation: stock `scripts/eval_multiGPU.sh` uses `torchrun` with NCCL and `torch.cuda.set_device`, which needs a GPU (README: >= 25 GB GPU memory, CUDA >= 12.2). On CPU use a one-process `gloo` group before calling `eval_multiGPU.main` (wrapper `runs/efm_eval_cpu.py` in the test-set bundle). Output line per step: `[correct, wrong_conserved, wrong_nonconserved, no_smiles_conserved, no_smiles_nonconserved]|not_symmetric|[(smiles, count, conserved), ...]`.
- Beam-search parameters: `beam_size` = frontier nodes kept per case per depth, `nbest` = distinct outcomes kept per node, `sample_size` = ODE samples per node (outcome probability = count / sample_size), `max_depth` = maximum number of chained steps.
- Success criterion (`check_if_successful`): an expected product counts as found ("EXACT") if its canonical, stereo-free SMILES is one component of a **terminal node** (a node with a self-loop, i.e. the model predicts no further change). Otherwise the best Tanimoto similarity (Morgan r=2, 2048 bits) to any node component is logged.
- Outputs: the stock script writes `result_chunk_<i>_s<seed>.pickle` (a list of `(networkx graph, root, (input, products), check)`) **only when every product of the case is found**, so failed cases leave no file. The driver `runs/efm_beam_driver.py` in the bundle saves every graph plus `summary.json`.
- Graph edges carry `count` (samples out of `sample_size`) and `rank`; node strings are mapped SMILES with explicit hydrogens.

### 2.6 Practical notes and pitfalls
1. A user-site package (`~/.local/lib/python3.10/site-packages`, containing `rdkit-pypi 2022.9.5`) shadowed the environment's RDKit here. Run with `PYTHONNOUSERSITE=1` and `LD_LIBRARY_PATH=$CONDA_PREFIX/lib`.
2. The scripts are run from the FlowER repository root, so a relative `TEST_FILE`, `MODEL_PATH` or `RESULT_PATH` resolves against that directory; use absolute paths.
3. Timing on 8 CPU cores: developer example (40 atoms, `SAMPLE_SIZE=64`, beam 5, depth <= 15) 14 min 13 s; ten bromodomain cases batched in one process (34-54 atoms, `SAMPLE_SIZE=32`, beam 3, depth <= 10) 13.5 min; one 94-atom case 14.4 min. Per-depth cost grows with the number of frontier nodes, so batch cases in one file.
4. Sampling is stochastic and no seed is set by `beam_predict.py`; repeat runs differ in probabilities and sometimes in the nodes visited.
5. The model only knows reactions in the mechanistic templates (about 250 reaction classes). Heterogeneous reactions (hydrogenation on Raney Ni, reductions by H2) are outside scope and return "no change".

## 3. Mechanistic_dataset generator (source of ground-truth elementary steps)
- Input: one overall reaction per line, `reactants>agents>products Reaction Class Name` (NameRxn names; the name must exist in `templates/Reaction_templates.py`, 252 names / 116 template groups). Reactants must include acids/bases/catalysts so that proton and species balance can be resolved (`AcidBase_lookup.py`).
- Output lines: `mapped_elementary_step|class|condition|step description` (+ `|<n>` pathway index when run through `run.py`).
- Run: `python ver2.py` or `bash run/generate_mechanism_data.sh` (edit `scripts/setting.py`; default `process = 32`). The stock multi-process writer numbers pathways in completion order, so drive single reactions yourself if you need the mapping (`runs/gen_one.py` in the bundle).
- Environment: `environment.yml` pins Python 3.8 and RDKit 2020.09.5. **The generator's own `data/test_data.txt` example (a Pd/COD Suzuki coupling) produces no output** (error "list index out of range" in the catalytic-cycle code); the same happened with RDKit 2020.09.5 and 2024.03.3. In our tests it handled simple polar mechanisms (esterification/etherification by alkyl halide, ester hydrolysis, NaBH4 reduction, nitration, sulfonamide formation) and failed on Pd-catalysed couplings, the HBTU amide coupling, and Grignard addition to a Weinreb amide.

## 4. Arrow Flow Matching (AFM)

### 4.1 What was used
The AFM code is the repository supplied by the user, `/home2/thomas/Documents/ArrowFlowMatching` (git HEAD `b74ee9d`; remote `github.com/mlnpapez/ArrowFlowMatching`). It was **not modified**: all work was done in a copy (`work_afm/ArrowFlowMatching`) to which only new scripts were added. The earlier local folder `Arrow_Flow_Matching/arrow-flow-matching-course` is a teaching course with a JavaScript simulator and is not the model.

| Item | Content (read from the repository) |
|---|---|
| Entry points | `train.py` (Lightning + Hydra), `eval.py` (step accuracy, pathway roll-out, validity/conservation), `scripts/experiment_*.py` (table, size sweep, interpretability, generalisation), `chem.py` (BE-matrix featurisation), `models/afm.py` (model, beam/sample decoding), `data.py`, `utils.py` (move decomposition `decompose`, pathway building, metrics) |
| Stated requirements | Linux with SLURM, NVIDIA GPUs (driver >= 570, CUDA 12.8), conda env `basic`: Python 3.12, torch 2.10.0+cu128, lightning 2.6.0, hydra-core 1.3.2, omegaconf 2.3.0, numpy 2.2.6, scipy 1.16.3, rdkit 2024.3.5, transformers 5.0.0, tokenizers 0.22.1, sentencepiece 0.2.1, pylatex 1.4.2 (`environment.yml`) |
| Defaults | `model=afm`: emb 512, 6 layers, 16 heads, d_ff 2048, `max_moves` 40, 4 GPUs, 30 epochs, batch 192 per GPU, lr 8.5e-4; "nano" size = `model.emb_dim=128 model.enc_filter_size=512` (1,271,621 parameters). README estimates for nano on an A100: about 16 min per epoch, about 1 h 45 min for the evaluation |
| Data | The FlowER mechanistic dataset, `data/flower_new_dataset/{train,val,test}.txt` (git-ignored, not in the repository; the same Figshare `data.zip` as in section 1 provides it) |
| **Checkpoints** | **None are shipped** (`*.ckpt`, `*.pt`, `data/` and `outputs/` are git-ignored). A trained model therefore has to be produced by `train.py`, or obtained from the authors |

### 4.2 Algorithm and input requirements (manuscript + code)
- State: the N x N bond-electron matrix over atom-mapped atoms (diagonal = lone-pair electrons 0..14, off-diagonal = bond order 0..3), Kekule-resolved, explicit hydrogens.
- Elementary event: one of four moves instead of an entry edit: LONE->BOND (-2,0,+1), BOND->LONE (0,+2,-1), HOMOLYSIS (+1,+1,-1), COLLIGATION (-1,-1,+1) (code names `LONE_TO_BOND`, `BOND_TO_LONE`, ...). Every move conserves E(B). STOP is allowed only where every atom's (element, lone electrons, bonding pairs) is in a local-validity table (`models/local_table.npy`, built from the training data on first use).
- Training data: each overall step (B_r, B_p) is decomposed offline into an ordered list of moves (`utils.decompose`); prefix states are sampled uniformly; loss = cross-entropy over 4N^2 + 1 classes (STOP included). 13 of the 1.93 M training steps have no usable target and are dropped.
- Inference (`model.decode`): `beam` (ranking by trajectory log-probability, `model.ranking=score`) or `sample` (draws ranked by frequency, `model.ranking=frequency`); at most `max_moves` = 40 moves per hypothesis, 10 candidates per step.
- **Input format = the FlowER step file** (section 2.3): one elementary step per line, `mapped_reactants>>mapped_products|pathway_tag` (explicit mapped hydrogens, charges in brackets). Consecutive lines with the same tag are linked into one pathway; `build_pathways` links steps by *byte-identical* product/reactant strings and needs exactly one source state per pathway. A *search* input (unmapped `reactants>>products`, like FlowER's `beam.txt`) is **not part of the repository**; `afm_search.py` (below) is our own port of FlowER's beam search onto AFM's step predictor.
- Bromodomain file for AFM: `inputs/bromodomain_elementary_steps_FlowER_format.txt` (27 steps, tags 1-6 = A1a, A1b, A2, A6, B1, B3). It passes through `read_steps`, `build_pathways` and the featuriser unchanged.

### 4.3 Running AFM without a GPU (what was done and what had to be changed)
The Hercules GPU is not usable at the moment (NVML error: kernel module 595.84 vs user-space library 595.99; a reboot or driver re-install would probably fix it), so everything ran on 8 CPU cores. The repository hard-codes `accelerator="gpu"`, bf16 and `.to("cuda")`; the CPU copies `train_cpu.py` / `eval_cpu.py` differ from `train.py` / `eval.py` only in accelerator, strategy, precision and device (`tools/cpu_patches.diff`, 16 changed lines). Other points that cost time:
1. Environment `afm` with the pinned versions above but CPU torch 2.10.0+cpu (plus networkx for the search script); `export PYTHONNOUSERSITE=1` (`~/.local` holds an RDKit that shadows the environment).
2. `export TORCHDYNAMO_DISABLE=1` (the model calls `torch.compile`; not needed on CPU).
3. `export TMPDIR=/tmp/afm_tmp`: with a long workspace path, DataLoader workers fail with "AF_UNIX path too long".
4. The first run on a split builds and caches the RDKit featurisation under `data/flower_new_dataset/cache/` (hours for the full training split); `data.subsample=N` trains on N steps only.
5. The default `eval.py` rolls out 3,000 pathways; use `rollout_pathways=<n>`; `eval.py` needs the same `model.emb_dim`/`model.enc_filter_size` overrides as the checkpoint.

Commands used (from `work_afm/ArrowFlowMatching`):
```
export TMPDIR=/tmp/afm_tmp PYTHONNOUSERSITE=1 PYTHONPATH=. TORCHDYNAMO_DISABLE=1 OMP_NUM_THREADS=8
# train (135 min): 50,000 random training steps, 6 epochs, batch 96, lr 3e-4, warm-up 500
python train_cpu.py model=afm model_name=afm_nano_cpu50k outputs_dir=outputs_cpu model.emb_dim=128 model.enc_filter_size=512 \
    model.devices=1 model.batch_size=96 model.max_epochs=6 model.lr=3e-4 model.warmup_steps=500 data.subsample=50000 \
    num_workers=6 model.val_predict_batches=2
# official evaluation on a custom data root whose test.txt holds the 27 bromodomain steps
python eval_cpu.py model=afm model_name=afm_nano_bromo ckpt_path=outputs_cpu/runs/afm_nano_cpu50k/checkpoints/best.ckpt \
    data.root=data_bromodomain model.decode=beam model.ranking=score rollout_pathways=6 model.emb_dim=128 model.enc_filter_size=512 model.devices=1
```
Scripts added (bundle `tools/afm/`): `afm_predict_steps.py` (ranked hypotheses and recorded move sequences for any step file), `afm_search.py` (mechanism search from unmapped flasks), `afm_gt_moves.py` (ground-truth moves with the repository's own `decompose`), `score_afm_predictions.py`, `train_cpu.py`, `eval_cpu.py`, `cpu_patches.diff`.

### 4.4 Ground-truth arrows for AFM
`route_data/ground_truth_moves_afm_repo.json` (bundle `ground_truth/`) holds, for all 27 steps, the move sequence produced by the repository's own `decompose` (all 27 were decomposable). It agrees with the independent re-implementation `tools/afm_moves.py` as a move multiset in 23 of 27 steps; the four that differ (A6 step 2, B1 steps 6 and 7, B3 step 1) differ because the repository takes the raw Kekule forms of the reactant and product, which adds ring-shift moves (C-C bond/lone-pair moves around the aromatic ring, e.g. 6 extra moves in B3 step 1). **The repository's decomposition is therefore the authoritative AFM target**; the re-implementation is kept only as a cross-check.

## 5. Bromodomain test set, EFM results and AFM results

### 5.1 Selected examples (ground truth = the published route)
Both final products are small (MW <= 500) and have experimentally measured bromodomain binding; both syntheses were read from the open-access full text (PMC) and every species was checked against PubChem and, for the final products and series members, against the local bromodomain database (InChIKey match).

| Route | Final product (SMILES) | MW | Bromodomain evidence | Published steps |
|---|---|---|---|---|
| A (primary) | compound 4d of Hewings et al., J. Med. Chem. 2011, 54, 6761 (doi 10.1021/jm200640v): `CCOc1cc(C(C)O)cc(-c2c(C)noc2C)c1` (racemic) | 261.32 | local DB / ChEMBL CHEMBL1828986: BRD4(1) IC50 4.8 uM, BRD2(1) 1.6 uM (AlphaScreen); PDB 3SVG (BRD4 BD1, contacts the conserved Asn) | 6 steps from 3-bromo-5-hydroxybenzoic acid: A1 EtBr/K2CO3/DMF (96%), A2 LiOH (95%), A3 HBTU Weinreb amide (80%), A4 MeMgBr (86%), A5 Suzuki with K[3,5-dimethylisoxazol-4-yl-BF3] (67%), A6 NaBH4 (81%) |
| B | PFI-1 of Fish et al., J. Med. Chem. 2012, 55, 9831 (doi 10.1021/jm3010515): `COc1ccccc1S(=O)(=O)Nc1ccc2c(c1)CN(C)C(=O)N2` | 347.40 | CHEMBL2179387: BRD4(1) IC50 220 nM, Kd 136 nM; PDB 4E96 | 3 steps from 3-methyl-3,4-dihydroquinazolin-2(1H)-one: B1 KNO3/H2SO4, B2 H2 / Raney Ni / AcOH, B3 ArSO2Cl / pyridine / DCM; alternative last step from the 6-bromo fragment hit by Pd-catalysed sulfonamidation (B3alt) |

Route B yields from the experimental section of the paper: B2 72% (isolated as the acetic acid salt), B3 34% after preparative HPLC; no procedure or yield is given for B1 (described as a known compound that was resynthesised) or B3alt. Reagents, solvents and conditions are as written in the scheme legends and experimental section; for route A the main text gives procedures for 4a-4d (steps A5 and A6 here), while the procedures for intermediates 10, 12 and 13 (steps A1-A4) are in the Supporting Information, which was not retrieved; the molar amounts quoted for 10 and 13 match the assigned structures. All reaction steps, building blocks and intermediates are in `bromodomain_ground_truth_routes.csv`; a longer list of small named bromodomain-active compounds from the local database (candidates for extension, with caveats) is in `bromodomain_small_molecule_candidates.csv`.

"Ground truth" has two layers. (i) The overall published steps above (reactants -> product per step); this is experimental. (ii) The elementary-step mechanisms of steps A1 (two sub-steps), A2, A6, B1 and B3, generated with the Mechanistic_dataset templates (27 mapped steps incl. identity steps); this is **template-derived, not observed**. For A3, A4, A5, B2 and B3alt the generator produced nothing, so no elementary-step ground truth exists for them.

### 5.2 Files for the two models
- `inputs/efm_beam_input_all11.txt`: EFM search inputs (format 2.4), one line per step/case (A1 is split into its ester and ether sub-steps because the generator produced nothing for the double alkylation; the double alkylation as a single EFM input was not run).
- `inputs/bromodomain_elementary_steps_FlowER_format.txt`: 27 mapped elementary steps in the shared train/test format of section 2.3 (pathway id = integer 1-6; mapping to case and step in `bromodomain_elementary_steps_index_map.json`). All 27 parse with FlowER's own `process_smiles` and conserve electrons.
- `ground_truth/ground_truth_elementary_steps.json`: the same steps with template descriptions and the move sequences of our re-implementation; `ground_truth/ground_truth_moves_afm_repo.json`: the move sequences from the AFM repository's own `decompose` (authoritative for AFM).
- AFM: `tools/afm/` (scripts, CPU patches), `results/afm/` (predictions, scores, search graphs, official metrics, training log), `bromodomain_afm_vs_efm_single_step.csv`, `bromodomain_afm_vs_efm_mechanism_search.csv`, and the trained nano checkpoint `afm_nano_cpu50k_best.ckpt` (15 MB; load with `model.emb_dim=128 model.enc_filter_size=512`).

### 5.3 EFM results (CPU, 8 cores, single seedless runs; `bromodomain_efm_results.csv`)
1. Developer example (`beam.txt`, 40 atoms, `SAMPLE_SIZE=64`, beam 5, depth <= 15): both listed products found as terminal nodes (EXACT), 14 min 13 s.
2. Stock single-step evaluation on 60 random test steps (every 200th line of `test.txt`, <= 70 atoms, 64 samples each): at least one correct sample in 60/60 steps; on average 76.4% of samples exactly correct; the most frequent outcome is the correct one in 50/60; 96.1% of samples valid and conserved.
3. Stock single-step evaluation on the 27 bromodomain template steps: at least one correct sample in 27/27 (19/19 non-identity steps); mean fraction of samples correct 82.7% (75.4% for the 19 non-identity steps); most frequent outcome correct in 24/27 (16/19 non-identity); wrong modal outcomes were B1 step 3, A1a steps 1 and 4.
4. Mechanism search on the 11 bromodomain cases (`SAMPLE_SIZE=32`, beam 3, nbest 3, depth <= 10): the expected product appears as a terminal node in 10/11. The exception is B2 (hydrogenation of the nitro group), where the model predicts no change in all three runs.
   - Replicate run (same settings): 8 of the 10 cases run again were found; A4 was missed and B2 failed again (A3 was not repeated).
   - Paper-default settings (`SAMPLE_SIZE=64`, beam 5, depth <= 15) for A4, A5, B2 and B3alt: A4, A5 and B3alt found, B2 not found; 29 min 21 s.
   - For the six cases with template ground truth (A1a, A1b, A2, A6, B1, B3) all template transitions were present in the predicted graph and the most probable path to the product followed the template path, in both runs. Path probabilities (product of count/sample_size over the path, run 1 / replicate): A1a 0.19/0.22, A1b 0.41/0.62, A2 0.69/0.82, A6 0.71/0.71, B1 0.21/0.27, B3 0.85/0.73.
   - Cases without template ground truth: A3 (HBTU) best path of 8 steps, probability 0.26, in the order of the 8 stages of the HBTU template; A4 probabilities 0.0003 (run 1) and 0.0007 (default settings); A5 0.020 / 0.004 / 0.0045, a Pd(0) oxidative addition - transmetalation - reductive elimination cycle (with the free boronic acid in place of the published trifluoroborate); B3alt 0.11 / 0.12 / 0.14 but via an uncatalysed Meisenheimer-type path with Pd as spectator, so the product is right and the mechanism does not match the published Pd-catalysed coupling.
5. Arrow-level view: converting the atom-mapped intermediates of each predicted best path into AFM moves gives the same number of moves per step as the template ground truth for A1a, A1b, A2, A6 and B3 (e.g. B3: 2 + 2 + 2), and 2 + 2 + 6 + 4 for B1, which equals the counts of the template's second nitration pathway (steps 1, 2, 6, 7 of the ground-truth list). Atom numbering differs between the two sources, so this compares counts, not individual arrows.

### 5.4 How to read these results
- The mechanism ground truth for six steps comes from the same template family on which FlowER was trained, so agreement shows consistency with that family, not independent confirmation of the chemistry.
- Training-data overlap (heavy-atom skeleton match, bonds ignored, over all 2,174,470 train/val/test steps): only four starting materials occur (3-methyl-3,4-dihydroquinazolin-2(1H)-one: 12 fragment occurrences in train (7 as reactant, 5 as product); 2-methoxybenzenesulfonyl chloride: 7 in train, 1 in test; 2-methoxybenzenesulfonamide: 1 in train; 3-bromo-5-hydroxybenzoic acid: 1 in train). None of the intermediates or of the two final products occurs.
- "Found" means the product is a terminal node of the beam-search graph; it does not mean the product is the most probable outcome. Check the path probability and, for catalysed steps, the mechanism.
- The model gets reagents as written on the input side; results for A3-A5 and B3alt depend on that choice (free boronic acid instead of the trifluoroborate; `[Pd]` as a bare atom; `[OH-]` for the base).

### 5.5 AFM results (CPU-trained nano model; read the caveat first)

**Caveat.** No AFM checkpoint exists in the repository, and the GPU could not be used, so the model tested here is a **nano AFM (1,271,621 parameters, emb 128) trained on CPU for 135 min on 50,000 randomly drawn training steps (2.6% of the 1.93 M steps), 6 epochs**. The manuscript's models are trained on the whole dataset for many epochs. Validation (2 batches, `val_predict_batches=2`) by epoch: loss 2.540 / 1.350 / 1.140 / 1.020 / 0.954 / 0.923, top-1 0.208 / 0.255 / 0.307 / 0.328 / 0.375 / 0.391; validity 1.000 throughout. The model was still improving when training stopped. The numbers below therefore show that the AFM pipeline runs end to end on the bromodomain data and what a minimal model does; they are **not** an estimate of the published AFM's accuracy, and they must not be set against the fully trained EFM as if both had the same training. A real checkpoint can be scored with the scripts in the bundle without changes (only the model-size overrides change).

**Calibration on the repository's own test split.** Official step evaluation (`eval_cpu.py`, beam 10, rank by score, `data.test_limit=500`, i.e. the first 500 lines of `test.txt`): top-1 step accuracy 0.602 (recorded product) / 0.670 (any recorded branch), ceiling 0.888, top-10 0.858; validity and electron / heavy-atom / proton conservation 1.000. The 27 bromodomain steps give 0.556 / 0.630 (ceiling 0.889) and top-10 0.778, so for this model they look comparable to ordinary test steps (27 steps only, so no difference can be claimed in either direction). Pathway metrics of the 500-line slice are not reported (the slice cuts pathways and only 2 were rolled out). A first attempt with 1,000 lines and 40 roll-out pathways was stopped after about 2 h because the roll-out had not finished; its single-step results were lost with it.

**Single steps (27 template steps; 19 non-identity + 8 "End of reaction" steps; `bromodomain_afm_vs_efm_single_step.csv`)**

| Metric | AFM nano, beam 10 (rank by log-prob) | AFM nano, 64 samples (rank by frequency) | EFM, 64 samples (stock checkpoint) |
|---|---|---|---|
| Reference product ranked first, all 27 steps | 15 / 27 | 15 / 27 | modal outcome correct 24 / 27 |
| Reference product ranked first, 19 non-identity steps | 7 / 19 | 7 / 19 | 16 / 19 |
| Reference product anywhere in the candidate list, 19 non-identity | 13 / 19 (top-10) | 12 / 19 | 19 / 19 |
| Mean share of the 64 samples equal to the reference, non-identity | n/a | 28.9% | 75.4% |
| Arrows equal to the AFM-repository ground truth, among the non-identity steps whose product is reached | 13 / 13 core match (10 / 13 identical) | 12 / 12 core (9 / 12) | n/a (EFM does not output arrows) |
| Identity ("End of reaction") steps recognised | 8 / 8 | 8 / 8 | 8 / 8 |

Official `eval.py` protocol (our CPU copy) on the same 27 steps, beam / score: top-1 step accuracy 0.556 (recorded product) or 0.630 (any recorded branch), ceiling 0.889; top-10 0.778; pathway roll-out top-1 0.500, top-10 0.667 (6 pathways); forced-step pathway top-1 0.333, top-10 0.667. Sample / frequency: top-1 0.556, top-10 0.704, same roll-out values. Validity and electron / heavy-atom / proton conservation were 1.000 in the official evaluation (top-1 and mean over the k candidates). (The ceiling is below 1 because some reactants have two recorded products in the template data, which a deterministic top-1 cannot both match.)

By step type: A2 (ester hydrolysis) and B3 (sulfonamide formation) are predicted correctly at rank 1 in every step (5/5 non-identity steps); A1a and A1b (alkylation) have the right product at rank 1 for step 2 and at rank 2-4 for steps 1 and 4; A6 (NaBH4) hydride transfer never appears in the 10 beams, protonation step at rank 2; B1 (nitration, 6 non-identity steps incl. the aromatic substitution and deprotonation) has the reference product at rank 5 for the nitronium step and never in the list for the others. Where the reference product was reproduced, the predicted arrows equal the ground-truth arrows, except that the repository's ground truth adds Kekule ring-shift moves (B3 step 1, 6 extra moves) and AFM may pick a symmetry-equivalent hydrogen (B3 step 3); both are ignored in the "core" comparison (C-C moves dropped, atom numbers replaced by elements).

**Mechanism search from the 11 unmapped flasks** (`afm_search.py`: AFM beam width 10 per state, frontier = best 3 or 10 states per depth, depth <= 10 / 12; success = product is a component of a terminal state; `bromodomain_afm_vs_efm_mechanism_search.csv`):

| Case | EFM (found; best-path probability, run 1) | AFM nano, frontier 3, depth 10 | AFM nano, frontier 10, depth 12 (best-path probability) |
|---|---|---|---|
| A1a ester alkylation | yes; 0.19 | no | yes; 0.034 (2 steps, template path) |
| A1b ether alkylation | yes; 0.41 | yes; 0.082 | yes; 0.082 (2 steps, template path) |
| A2 ester hydrolysis | yes; 0.69 | yes; 0.45 | yes; 0.45 (2 steps, template path) |
| A3 Weinreb amide (HBTU) | yes; 0.26 (8 steps) | yes; 0.0024 (6 steps) | yes; 0.0024 (6 steps) |
| A4 Grignard | yes; 0.0003 | no | no (product reached only in a non-terminal state, p = 1e-6) |
| A5 Suzuki | yes; 0.020 | no | no |
| A6 NaBH4 reduction | yes; 0.71 | no | no |
| B1 nitration | yes; 0.21 | no | no |
| B2 nitro hydrogenation | **no** | no | no |
| B3 sulfonylation | yes; 0.85 | no | yes; 0.055 (3 steps, template path) |
| B3alt Pd sulfonamidation | yes; 0.11 | yes; 0.0049 (2 steps) | yes; 0.0049 (2 steps) |
| **Found** | **10 / 11** | **4 / 11** | **6 / 11** |

For the four cases with template ground truth that AFM solves, every state on its best path is a state of the template mechanism. For B3alt the AFM path has two steps (the sulfonamide nitrogen attacks the C-Br carbon and bromide leaves, with Pd as a spectator), the same kind of uncatalysed path as EFM's: the product is right, the mechanism is not the published Pd-catalysed cycle. The A3 path (6 steps, p = 0.0024) runs through carboxylate formation, attack on the uronium, amine addition, collapse and release of tetramethylurea / HOBt, i.e. the HBTU sequence, with a much lower probability than EFM's 0.26. Search settings are not identical to EFM's (EFM: 32 samples, beam 3, nbest 3, depth <= 10), so the columns are indicative.

### 5.6 What the comparison does and does not show
1. Both models run on the same input file; EFM (full training, 16.3 M parameters) reproduces 10/11 route steps and every template step at the sample level, the CPU-trained AFM nano 6/11 with a wider search, and 15/27 template steps at rank 1. The difference is dominated by training scale: AFM saw 2.6% of the data for 6 epochs; the evaluation therefore says nothing about whether AFM is better or worse than EFM when both are trained fully.
2. What AFM adds is an explicit arrow sequence per step. In our run every reproduced step had the ground-truth arrows (up to ring-shift moves and symmetry-equivalent hydrogens), and every prediction was valid and conserved (validity 1.000). EFM gives only the intermediate structures; arrows have to be read from the matrices (section 5.3, item 5).
3. Failures of AFM nano are concentrated in steps that are rare or structurally long in the training data: aromatic substitution (B1), hydride transfer (A6), organometallic cycles (A4, A5) and the two proton-transfer steps of alkylation. EFM's single failure (B2, catalytic hydrogenation) is a coverage gap (no template), and AFM also fails it.
4. Ground truth for steps A1, A2, A6, B1 and B3 is the template mechanism, so agreement is consistency with the dataset family, not experimental confirmation (section 5.4). Experimental ground truth is only the published overall route.
5. A fair AFM-vs-EFM comparison needs the authors' trained AFM checkpoint (or a GPU run of the 30-epoch recipe: about 16 min per nano epoch on an A100 according to the README; the full model is larger). With such a checkpoint the commands of section 4.3 and the scripts in `tools/afm/` reproduce every table here.
