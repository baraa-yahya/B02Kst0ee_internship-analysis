# Angular analysis of $B^0 \to K^{*0} e^+ e^-$ at LHCb

Code and figures from my M1 internship at IJClab (Orsay), in the LHCb group.

## Physics

The decay $B^0 \to K^{*0}(\to K^+\pi^-)\, e^+e^-$ is a $b \to s\ell\ell$ flavour-changing neutral current. It is absent at tree level in the Standard Model, so it is sensitive to new particles in loops.

This work studies the high-$q^2$ region, $q^2 > 14~\mathrm{GeV}^2$, where $q^2$ is the invariant mass squared of the dielectron pair. The decay is described by three angles, $\theta_\ell$, $\theta_K$ and $\phi$. Their distribution gives the angular observables $F_L$, $A_{\rm FB}$ and $S_{3,4,5,7,8,9}$.

## Analysis

- **Samples:** selection of data and simulation, with a BDT against background.
- **Backgrounds:** combinatorial, studied with same-sign and $\mu e$ samples, and partially reconstructed $B^+ \to K^+\pi^+\pi^- e^+e^-$.
- **Mass fit:** signal and background components of the $B^0$ candidate mass.
- **Acceptance:** angular efficiency of detector and selection, parametrised with Legendre polynomials.
- **Angular fit:** unbinned fit of the three angles, with Standard Model predictions from `flavio` and toy studies.

## Layout

| Folder | Content |
|---|---|
| `samples/` | sample production and variable distributions |
| `kpipi_reweighting/` | decay angles and $K\pi\pi$ weights |
| `backgrounds/` | background studies |
| `mass_fits/` | mass fits |
| `acceptance/` | angular acceptance |
| `angular_fits/` | angular fits, predictions and toys |

## Running

No data or simulation is included, and the scripts need the LHCb software environment and samples.

    pip install -r requirements.txt
    export B02KST_DIR=...        # working directory
    export B02KST_SAMPLES=...    # ROOT samples
    export KPIPI_UTILS_DIR=...   # folder containing utils_wrkpipi
