# Minimal Constraint Relaxation in Multiview Autocalibration

---

## 🔧 Macaulay2 (M2)

### Table 1: Symbolic + monoHC Experiments

#### 1. Environment setup

```bash
source .setup
```

#### 2. Generate relaxation patterns (1–5 variable cases)

```bash
python scripts/data-prep/generate_full_data.py --ext m2 --dir data/1-vars-m2 --num-each 15 --total-elements 45 --combination-size 1
python scripts/data-prep/generate_full_data.py --ext m2 --dir data/2-vars-m2 --num-each 15 --total-elements 45 --combination-size 2
python scripts/data-prep/generate_full_data.py --ext m2 --dir data/3-vars-m2 --num-each 15 --total-elements 45 --combination-size 3
python scripts/data-prep/generate_full_data.py --ext m2 --dir data/4-vars-m2 --num-each 15 --total-elements 45 --combination-size 4
python scripts/data-prep/generate_full_data.py --ext m2 --dir data/5-vars-m2 --num-each 15 --total-elements 45 --combination-size 5
```

#### 3. Symbolic dimensions

```bash
mkdir -p results
M2 --script symbolic-simple.m2 \
   --seed=0 \
   --pattern="ff000" \
   --input-file=data/1-vars-m2/0-0-1.m2 \
   --output-file=results/001-sym.csv
```

#### 4. Numerical root counts (monoHC)

```bash
M2 --script monoHC-simple.m2 \
   --seed=0 \
   --pattern="ff000" \
   --input-file=data/1-vars-m2/0-0-1.m2 \
   --output-file=results/001-monoHC.csv
```

---

## 🔍 UC Analysis (Symbolic)

Compute algebraic dependency pairs for full calibration `fguvs`:

```bash
M2 --script symbolic-simple.m2 \
   --seed=0 \
   --pattern="fguvs" \
   --input-file=data/5-vars-m2/1-2-2.m2 \
   --output-file=results/fguvs.csv
```

Evaluate UC rate:

```bash
python scripts/UC-rate.py --input-dir=results
```

---

## 🧮 Julia Environment

Install all Julia dependencies:

```bash
cd jl
julia setup.jl
```

---

## 🧪 Offline Scoring (Synthetic, Julia)

### 1. Generate relaxation combinations (Julia format)

```bash
cd jl/synthetic
python data-prep/generate_full_data.py --ext jl --dir data/full_jl --num-each 15 --total-elements 45 --combination-size 5
```

### 2. Run offline scoring for the (1,2,2) family

```bash
julia kruppa-all-relax.jl \
   --stddev=0.0 \
   --num-evals=3 \
   --if-sampleK=true \
   --if-scale-img-coords=true \
   --epipolar-algo="6-points" \
   --in-path=data/full_jl/1-2-2.jl \
   --out-path="results/all.csv"
```

---

## 🧠 Synthetic Image Experiments (Main Comparison)

```bash
# ==== Kruppa-BnB ====
cd kruppa-julia/Relative-Pose-AutoCalibration
julia kruppa-BnB/main.jl \
    --refine-algo="none" \
    --if-scale-img-coords=true \
    --out-path="synthetic/results/kruppaBnB-noRefine-NDC.csv"

cd kruppa-julia/Relative-Pose-AutoCalibration/synthetic

# ==== Kruppa ====
julia main.jl \
    --if-scale-img-coords=true \
    --solver="kruppa" \
    --out-path="results/kruppa-NDC.csv"

# ==== Global-Best ====
julia main.jl \
    --if-scale-img-coords=true \
    --solver="single-best" \
    --in-path results/subsets/6pts-NDC-polyhedral/top5/ranked-top.csv \
    --out-path="results/globalBest-NDC.csv"
```

---

## ⚙️ Important Parameters

* `stddev`
  Standard deviation of Gaussian noise on image measurements (px).

  * `0.0` → noiseless synthetic scenes
  * larger values → more challenging, realistic scenarios

* `num-evals`
  Number of synthetic scenes to generate and evaluate (each with its own poses, 3D points, and optionally sampled intrinsics).

* `epipolar-algo`
  Minimal epipolar solver:

  * `"6-points"` (default)
  * `"7-points"`
  * `"8-points"`

* `if-sampleK`
  Whether to randomly sample a fresh ground-truth intrinsic matrix (K_{\text{gt}}) per scene.

  * `true`  → sample new (K_{\text{gt}}) for each scene
  * `false` → use fixed default (K_{\text{gt}})

* `if-scale-img-coords`
  Whether to convert image coordinates and (K) to Normalised Device Coordinates (NDC) via `get_NDC_mat` (mapping to ((-1,1))); improves numerical conditioning.

* `solver`
  Calibration solver family:

  * `"kruppa"`      → classical Kruppa-based baseline
  * `"single-best"` → relaxation-based *Global-Best* solver (using `in-path`)
  * `"ours"`        → our generic solver variants (additional flags control behaviour)

---

## Ablation: ParamHC vs PolyhedralHC (with/without NDC)

```bash
# PolyhedralHC + NDC
julia main.jl \
    --if-scale-img-coords=true \
    --if-paramHC-wh-monoHC=true \
    --dir-monoHC-sols results/monoSols-randomRT \
    --solver="single-best" \
    --in-path results/subsets/6pts-NDC-polyhedral/top5/ranked-top.csv \
    --out-path="results/globalBest-NDC-monoHC.csv"

# PolyhedralHC (no NDC)
julia main.jl \
    --solver="single-best" \
    --in-path results/subsets/6pts-NDC-polyhedral/top5/ranked-top.csv \
    --out-path="results/globalBest-vanilla.csv"

# ParamHC only
julia main.jl \
    --if-paramHC-wh-monoHC=true \
    --dir-monoHC-sols results/monoSols-randomRT \
    --solver="single-best" \
    --in-path results/subsets/6pts-NDC-polyhedral/top5/ranked-top.csv \
    --out-path="results/globalBest-monoHC.csv"
```

---

## 🌍 Real-World Image Experiments

### Preprocessing

All preprocessed `.h5` files used in the paper are stored under:

```bash
jl/dataset/
```

If you want to regenerate them, install Python dependencies:

```bash
pip install pycolmap h5py
```

Then run the preprocessing scripts.

#### Strecha 2008 (Brussel, Rathaus, Semper)

```bash
python preprocess-realImgs/strecha_stereo_2008.py \
    --root ../mvg-data/strecha08/brussel/ \
    --intersection \
    --out_h5 Relative-Pose-AutoCalibration/dataset/strecha08/brussel_bundle.h5

python preprocess-realImgs/strecha_stereo_2008.py \
    --root ../mvg-data/strecha08/rathaus/ \
    --intersection \
    --out_h5 Relative-Pose-AutoCalibration/dataset/strecha08/rathaus_bundle.h5

python preprocess-realImgs/strecha_stereo_2008.py \
    --root ../mvg-data/strecha08/semper/ \
    --intersection \
    --out_h5 Relative-Pose-AutoCalibration/dataset/strecha08/semper_bundle.h5
```

#### COLMAP Public Dataset (South Building, Gerrard Hall)

```bash
python preprocess-realImgs/colmap_public.py \
    --model_dir ../mvg-data/colmap/south-building/sparse \
    --min_views 4 \
    --out_path Relative-Pose-AutoCalibration/dataset/colmap-public/south-building_bundle.h5

python preprocess-realImgs/colmap_public.py \
    --model_dir ../mvg-data/colmap/gerrard-hall/sparse \
    --min_views 4 \
    --out_path Relative-Pose-AutoCalibration/dataset/colmap-public/gerrard-hall_bundle.h5
```

#### SfM-eval (Fountain-P11, Castle-P19, Herz-Jesus-P8, Entry-P10)

Example pattern (Fountain-P11):

```bash
# Run COLMAP
python preprocess-realImgs/SfM-Eval/run-pyCOLMAP.py \
    --force \
    --K_txt ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt \
    --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/

# Process COLMAP outputs into .h5
python preprocess-realImgs/SfM-Eval/process-pyCOLMAP-results.py \
    --gt_path=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/colmap_sparse_gt.npz \
    --K_txt ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt \
    --out_path=Relative-Pose-AutoCalibration/dataset/fountain-P11_processed.h5
```

Repeat the same pattern for:

* `castle-P19`
* `Herz-Jesus-P8`
* `entry-P10`
  (by substituting scene name and paths accordingly).

---

## Running Solvers on Real-World Datasets

```bash
cd kruppa-julia/Relative-Pose-AutoCalibration/

# ==== Kruppa-BnB ====
julia kruppa-BnB/main.jl \
    --data-path="dataset/SfM-eval/castle-P19_processed.h5" \
    --if-scale-img-coords=true \
    --epipolar-algo="6-points" \
    --refine-algo="none" \
    --out-path="solver/results/bnb.csv"

cd solver/

# ==== Kruppa ====
julia main.jl \
    --ransac-iters=3 \
    --data-path="../dataset/SfM-eval/castle-P19_processed.h5" \
    --if-scale-img-coords=true \
    --epipolar-algo="6-points" \
    --solver="kruppa" \
    --out-path="results/6pts-kruppa.csv"

# ==== Global-Best ====
julia main.jl \
    --ransac-iters=3 \
    --data-path="../dataset/SfM-eval/castle-P19_processed.h5" \
    --if-scale-img-coords=true \
    --epipolar-algo="6-points" \
    --solver="single-best" \
    --in-path ../synthetic/results/subsets/6pts-NDC-polyhedral/top5/ranked-top.csv \
    --out-path="results/globalBest.csv"
```

---

## SM: Reconstruction Experiment with COLMAP

**Step 0.** Run the autocalibration solvers above to produce CSVs with initial intrinsics (K).

**Step 1.** Run COLMAP with different initialisation strategies.

Example: COLMAP’s internal guess (no external (K)):

```bash
python preprocess-realImgs/SfM-Eval/colmap-est.py \
    --force \
    --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/ \
    --single_camera \
    --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess
```

Variants:

* `--k_ba` for “guess + K-BA”
* `--K_txt=... --gt_K=... --k_ba` for oracle `COLMAP_gt + K-BA`
* `--K_txt=.../bnb-noRefine/seed0.csv` for `Kruppa-BnB + K-BA`
* `--K_txt=.../kruppa/seed0.csv` for `Kruppa + K-BA`
* `--K_txt=.../singleBest/seed0.csv` for `Global-Best + K-BA`

Use the same pattern for other scenes:
`entry-P10`, `castle-P19`, `Herz-Jesus-P8`.

Full cmds are below
```bash
# === COLMAP_guess
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/ --single_camera --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/ --single_camera --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/guess
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/ --single_camera --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/guess
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/ --single_camera --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/guess

# === guess + K-BA
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/ --single_camera --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess_KBA
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/ --single_camera --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/guess_KBA
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/ --single_camera --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/guess_KBA
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/ --single_camera --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/guess_KBA


# === COLMAP_gt + K-BA (oracle)
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/ --single_camera --K_txt=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/gt_KBA
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/ --single_camera --K_txt=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/gt_KBA
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/ --single_camera --K_txt=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/gt_KBA
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/ --single_camera --K_txt=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt --k_ba --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/gt_KBA

# # =========  Solvers + K-BA
# === bnb
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/fountain-P11/bnb-noRefine/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/bnb/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/entry-P10/bnb-noRefine/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/bnb/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/castle-P19/bnb-noRefine/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/bnb/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/Herz-Jesus-P8/bnb-noRefine/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/bnb/seed0

# === kruppa
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/fountain-P11/kruppa/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/kruppa/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/entry-P10/kruppa/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/kruppa/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/castle-P19/kruppa/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/kruppa/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/Herz-Jesus-P8/kruppa/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/kruppa/seed0

# === singleBest
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/fountain-P11/singleBest/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/singleBest/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/entry-P10/singleBest/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/singleBest/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/castle-P19/singleBest/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/singleBest/seed0
python preprocess-realImgs/SfM-Eval/colmap-est.py --force --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/ --single_camera --k_ba --K_txt=Relative-Pose-AutoCalibration/solver/results/6pts/SfM-eval/Herz-Jesus-P8/singleBest/seed0.csv --colmap_dir Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/singleBest/seed0

```


**Step 2.** Evaluate BA-refined (K) against ground truth.

Example (COLMAP guess, Fountain-P11):

```bash
python preprocess-realImgs/SfM-Eval/colmap-eval.py \
    --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images \
    --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess/sparse/0 \
    --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess/colmap_metrics.txt \
    --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt
```

Repeat with:

* `guess_KBA`, `gt_KBA`
* `bnb/seed0`, `kruppa/seed0`, `singleBest/seed0`
  by substituting the corresponding `--sparse` and `--metrics` paths.



Full cmds are below;

```bash
# === COLMAP_guess
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/guess/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/guess/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/guess/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/guess/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/guess/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/guess/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt

# === guess + K-BA
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/guess_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/guess_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/guess_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/guess_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/guess_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/guess_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/guess_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt

# === COLMAP_gt + K-BA (oracle)
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/gt_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/gt_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/gt_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/gt_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/gt_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/gt_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/gt_KBA/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/gt_KBA/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt

# =========  Solvers + K-BA
# === bnb
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/bnb/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/bnb/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/bnb/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/bnb/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/bnb/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/bnb/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/bnb/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/bnb/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt

# === kruppa
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/kruppa/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/kruppa/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/kruppa/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/kruppa/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/kruppa/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/kruppa/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/kruppa/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/kruppa/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt

# === singleBest
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/singleBest/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/fountainP11/singleBest/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/singleBest/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/entryP10/singleBest/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/entry-P10/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/singleBest/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/castleP19/singleBest/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/castle-P19/images/K.txt
python preprocess-realImgs/SfM-Eval/colmap-eval.py --img_dir ../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/fountain-P11/images --sparse Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/singleBest/seed0/sparse/0 --metrics Relative-Pose-AutoCalibration/solver/results/COLMAPs/HerzJesusP8/singleBest/seed0/colmap_metrics.txt --gt_K=../mvg-data/SfM_quality_evaluation/Benchmarking_Camera_Calibration_2008/Herz-Jesus-P8/images/K.txt
```

