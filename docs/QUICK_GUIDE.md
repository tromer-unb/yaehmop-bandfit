# Quick guide — from CIF and PNG to YAeHMOP bands

**For anyone with a CIF and a picture of the bands who wants to fit and reproduce a material's spectrum.** This is the single-material workflow for non-magnetic semiconductors with a positive gap and references of 2, 4, 6 or 8 bands. The example below uses the name MoS2, but the **CIF and the PNG are supplied by the reader**. It is not an automatic DFT reproduction from the CIF.

## 0. Graphical interface

If you prefer windows to the command line, use the graphical interface:

~~~bash
./install.sh                      # once: creates the conda environment yaehmop-bandfit (with PySide6)
conda activate yaehmop-bandfit
python band_fit_gui.py
~~~

The window has the list of tasks on the left, the form of the chosen task in the middle and the **Runs**
panel on the right (status, time, calls and best cost of each fit; for the selected fit, the *Log*, the live
*Progress* plot and the *Results*: all figures and metrics). Every field has a tooltip and a ▾ list of typical
values; *Show command* shows the equivalent command line.

- **Fit to image** (picture + structure): choose the structure and the picture (PNG/JPEG/TIFF/WebP or CSV), the
  energy limits and the k path (or a *standard path*), *Preview* to check the curves that were read, then
  *Run fit*. At the end the EHT bands are drawn over your picture. To try it:
  *Load INI* → `examples/gui_mos2/MoS2_2bands.ini`, structure `MoS2_monolayer.vasp`, picture
  `MoS2_PBE_2bands.png` (MoS₂ monolayer, RMSE 0.074 eV in about 1 min).
- **Fit to DFT**: choose the folder of the band calculation (package detected: VASP, QE, SIESTA, FHI-aims,
  Wannier90), *Preview*, *Run fit*. Metals: the interface offers `objective = metal`. Spin-polarized:
  *Fit both spins* fits up and down together and writes `huckel-SP.dat`.
- **Family fit** (one table for several systems): *Add DFT folders…* (several folders at once) or
  *Add picture member…*, train/test role, weight and per-member keys in the table, shared settings
  above, mode (*Fit*, *Validate only*, *Prepare only*, *Evaluate an earlier fit*) and *Run*; the YAML
  manifest is written automatically (*Show YAML*, *Save*, *Load…*).
- **Spin-orbit**, **Spin combine**, **Frozen transfer**, **Compare strategies** and **Image tools**.

When a fit ends, a window opens with the comparison against the original data. Details in
[GUI.md](GUI.md).

**Language:** the interface is available in English, Portuguese, Spanish, German, French and Russian. Use the
*Language* menu (the choice is remembered) or `BANDFIT_LANG=pt python band_fit_gui.py`; on the first start the
system language is used. The help of the command-line options and the logs stay in English.

**Faster fits (November 2026):** `overlap_radius = auto` (in `[fit]` or `--overlap-radius auto`) picks, per
system, the smallest converged radius of the lattice sums; the population optimizers (CMA-ES, DE, GA, Bayes)
evaluate each generation in parallel (`--parallel`, default: cores / systems); `--optimizer alternating`
alternates YAeHMOP stages with fast numpy stages in which only Hii and K change (S(k) cached). For anatase
TiS₂ one evaluation dropped from 1.1 s to 64 ms (13 ms in the fast stages). For 2D slabs, where YAeHMOP is
already cheap, use `cmaes` with a parallel population.

## 1. Install and place the files

~~~bash
git clone https://github.com/tromer-unb/yaehmop-bandfit.git
cd yaehmop-bandfit

python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

mkdir -p inputs/MoS2
cp /path/to/structure.cif inputs/MoS2/structure.cif
cp /path/to/bands.png inputs/MoS2/bands.png
cp examples/configs/material_2bands_template.ini inputs/MoS2/file.ini
~~~

**Raw DFT data as the reference:** instead of the picture, give the folder of the band calculation and the package: `python USER_WORKFLOW/bands_fit.py config.ini --dft-dir path/bands --dft-code vasp` (or `qe`, `siesta`, `aims`). The program reads the eigenvalues, the k points, the structure and the number of occupied bands straight from the files. Every fit writes the `fitting/` folder with the Hückel parameters, the comparison figure (reference in blue, Hückel in dashed red, errors in the figure) and the YAeHMOP Hamiltonian and overlap matrix as text: `huckel-NP.dat` and `basis_set-NP` in the WanTiBEXOS format (H(R) and S(R)) and `hamiltonian_overlap_k.dat` (H(k) and S(k) at the high-symmetry points). Details in [DFT_REFERENCE.md](DFT_REFERENCE.md); real examples in `validation/`.

In place of the CIF you can use a structure file from **VASP** (POSCAR/CONTCAR/OUTCAR/vasprun.xml), **Quantum ESPRESSO** (pw.x input with any `ibrav`, or output), **SIESTA** (.fdf/.XV/.STRUCT_OUT) or **FHI-aims** (geometry.in/output). The format is detected automatically; to force it, use `--structure-format`. Details in [STRUCTURE_FORMATS.md](STRUCTURE_FORMATS.md).

Edit **inputs/MoS2/file.ini**. It must contain the energy limits of your picture (**emin**, **emax**), **the actual path in reciprocal space** of your DFT calculation, the labels and **n_pairs**. The template uses Γ–M–K–Γ and −6/+6 eV **as an example, not as information determined automatically for every CIF**.

To compute real EHT spectra, use **our fork of YAeHMOP, [ac-dias/yaehmop](https://github.com/ac-dias/yaehmop)**: it is the one to use for fitting. `./install.sh --build-yaehmop` builds the fork and stores its path in the conda environment. The fork is the original YAeHMOP plus p double-zeta orbitals (needed for `--basis-dz X:p`, e.g. the interlayer coupling of layered materials), spin polarization, spin–orbit coupling and fixes; with single-zeta tables it gives exactly the bands of the original. The original YAeHMOP silently ignores the second p exponent, and BandFit stops with an error in that case. To use an existing build, give the paths:

~~~bash
export YAEHMOP_BIND=/path/to/yaehmop/bind
export YAEHMOP_PARAM_FILE=/path/to/yaehmop/eht_parms.dat
~~~

## 2. Check and standardize the PNG (no fitting)

~~~bash
python USER_WORKFLOW/inspect_png.py inputs/MoS2/bands.png \
  --outdir outputs/inspection

python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --prepare-only --outdir outputs/MoS2
~~~

**Open outputs/MoS2/reference_prepared/extraction_preview.png.** Check visually that the extracted curves match the curves and the visible crossings of the source.

If the program does not identify the colors, give the rectangle and the actual colors of the plot:

~~~bash
python USER_WORKFLOW/prepare_band_png.py inputs/MoS2/bands.png \
  --mode colors --n-pairs 1 \
  --emin -6 --emax 6 \
  --bbox 110,80,920,650 \
  --colors '#c82d37,#1c7ad5' \
  --outdir outputs/MoS2_png
~~~

**The bbox numbers and colors above are illustrative.** The command creates **bands_2_layers.png**, **extracted_curves.csv**, **extraction_preview.png** and **extraction_qa.json**. The layered PNG is standardized and encodes different bands in different bits of the same pixel. **It does not recover lines that are completely hidden in the image.**

## 3. Run the single-material fit (runs YAeHMOP)

~~~bash
python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --pairs 1 --budget 400 \
  --outdir outputs/MoS2
~~~

Results:

| File | What it provides |
|---|---|
| outputs/MoS2/bands_comparison.png | DFT and EHT curves overlaid |
| outputs/MoS2/bands_comparison.pdf | The same comparison as PDF |
| outputs/MoS2/bands_comparison.csv | Numerical bands and their differences |
| outputs/MoS2/fit/param_best_native.dat | Fitted native atomic table |
| outputs/MoS2/fit/fit.json | Optimization and parameters, including K |
| outputs/MoS2/run_summary.json | RMSE, K, settings and provenance |

**--pairs 1 = 1V+1C**, **--pairs 2 = 2V+2C**, **--pairs 3 = 3V+3C**, **--pairs 4 = 4V+4C**. To increase the number of bands, the reference must contain that many true curves.

## 4. Reproduce ALL the bands of the physical Hamiltonian, without refitting

~~~bash
python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --from-fit outputs/MoS2/fit/fit.json \
  --outdir outputs/MoS2_full
~~~

The command writes **bands_full.png**, **bands_full.pdf**, **bands_full.csv** and **bands_full.npz**. CSV/NPZ include all computed physical orbital eigenvalues; **the bands not selected for fitting were not optimized directly**.

## 5. When to use a CSV instead of the PNG

If the curves in the PNG overlap, are incomplete or have the same color, prefer tabulated energies. An example of the file **structure**:

~~~csv
x,band_1,band_2
0.00,-1.20,1.80
0.05,-1.25,1.75
0.10,-1.31,1.70
~~~

The complete file needs at least 15 rows, with x increasing from 0 to 1 and bands sorted by energy. Save it as **inputs/MoS2/bands.csv** and run:

~~~bash
python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --image inputs/MoS2/bands.csv --mode csv \
  --pairs 1 --budget 400 \
  --outdir outputs/MoS2_csv
~~~

In the current GitHub version, **--image and --png are aliases of the same option**.

## 6. Transferability and special cases

To **only view** archived transfer experiments, without running DFT or fitting:

~~~bash
python3 quick.py chemical-transfer
python3 quick.py transfer
~~~

For one table shared by several materials use **family_fit.py** (section 7 and [FAMILY_FIT.md](FAMILY_FIT.md)): it accepts DFT folders from any code (gapped or metallic, spin-polarized), pictures and CSV, train/test roles and, per member, weight, overlap radius and objective weights. The old prototype **parameter_fitter/fit_shared.py** traces all orbitals (not the 2/4/6/8-band contract); it now also writes `systems/<name>/fitting/` with H(R) and S(R). See the [specific guide](SHARED_FITTING.md).

Fitting from a picture requires identifiable bands and gap, a supported orbital basis and a correct k path. Graphene with a Dirac cone, metals, magnetic systems and SOC need specialized treatment. The **carbon 2p** double-zeta patch is experimental, separate from the original executable, and does not automatically validate double-zeta bases of other elements.

**More details:** [complete tutorial](FIT_YOUR_MATERIAL.md), [image input](IMAGE_INPUT.md), [flags](CLI_REFERENCE.md) and [installation](INSTALLATION.md).


## 7. Newer commands: choosing a path, frozen transfer and a family of materials

To decide which path to start with, without running YAeHMOP:

~~~bash
python USER_WORKFLOW/strategy_advisor.py --cif YOUR.cif --reference bands.png   --goal direct --electronic semiconductor --bands auto
~~~

**DIRECT mode:** described in the previous sections. It fits the parameters for the given material from its calibrated DFT PNG/CSV.

**FROZEN TRANSFER mode:** first fit the source system and keep outputs/source/run_summary.json. For another CIF with its own reference, run:

~~~bash
python USER_WORKFLOW/frozen_transfer.py TARGET.cif TARGET.ini   --source-run outputs/source/run_summary.json --pairs 1   --outdir outputs/target_frozen
~~~

The program reapplies exactly the table and K of the source, computes the physical spectrum with YAeHMOP once and measures the RMSE of the 2 bands, with no new optimization. Outputs: bands_comparison.png, bands_full.npz, transfer_report.json and the PNG QA. **This is not equivalent to a blind test if the target already influenced the earlier development.** New elements absent from the source table cannot have guessed parameters.

**FAMILY mode:** to fit **one shared vector** on two or more CIFs and evaluate another, fully held-out CIF:

~~~bash
cp examples/transfer/family_template.yaml family.yaml
# Edit names, CIFs, PNGs/CSV, INIs and role: train/test.
python USER_WORKFLOW/family_fit.py family.yaml --validate-only
python USER_WORKFLOW/family_fit.py family.yaml --prepare-only --outdir outputs/family
# Check all the training band previews.
python USER_WORKFLOW/family_fit.py family.yaml --fit --budget 400 --outdir outputs/family
~~~

**Fixed parameters (`freeze`):** `freeze: Ti K` in the manifest (or `--freeze "Ti K"`, `[fit] freeze` in the INI) keeps the parameters at their start values (`start_from` and its K; with a bare table, give `start_K`) and fits only the rest. It accepts `K`, an element (`Ti`), a shell (`Ti:d`) or one parameter (`S:p:zeta1`). It carries an element from one composition to another: Ti and K of TiS₂ fixed, only Se fitted in TiSe₂.

Test references are opened to compute the errors only **after** the parameters are frozen. Training references must have 2, 4, 6 or 8 curves selected per entry according to n_pairs.

**PNG:** any ordinary raster needs axes in eV, the k path of the CIF and identifiable curves. bands_N_layers.png is generated automatically as 8-bit with one bit per band, preserving crossings that are **already visible**. It does not reconstruct fully hidden curves. Prefer CSV for coincident curves. See the [PNG guide](PNG_STANDARD.md) and [full start page](START_HERE.md).

**Physical limit:** this public workflow does not automatically handle 1T metals, the graphene Dirac cone or SOC. P27/P28 showed that a smaller band error can worsen the Fermi surface. Do not mix direct optimization with transfer and do not attribute universal validity to the model.