# Compressive Sensing Reconstruction with OMP

Final project of the Digital Signal Processing lab. The question it tries to answer: can a non-stationary signal, here a short piece of ECG, be rebuilt from far fewer random measurements than the Nyquist rate would ask for? It works because the ECG is compressible in the DCT domain, and the reconstruction is done with Orthogonal Matching Pursuit (OMP). Everything is MATLAB written from scratch, with no compressed sensing toolbox and not even the built-in `dct`.

## How it works

255 samples of an ECG record are taken, the mean is removed and the amplitude is normalized. The signal is then moved to the DCT-2 domain by `my_dct`, and its sparsity there is measured in two ways: how many of the largest coefficients are needed to hold 99% of the energy, and how many can be kept before the truncation error passes 1e-5.

For the compressed measurements, a random Bernoulli matrix (entries of plus or minus 1, scaled by 1/sqrt(M)) is multiplied with the signal. The effective measurement matrix is that matrix times the inverse-DCT dictionary, which is built column by column with `my_idct`. OMP then picks the most correlated column, solves a least-squares problem on the columns chosen so far, updates the residual, and repeats until it hits 100 iterations, runs out of measurements, or the residual drops below 1e-6. This is done for three compression ratios: 0.3, 0.5 and 0.7 of the signal length.

## Results

| Ratio | Measurements | MSE | SNR |
|---|---|---|---|
| 0.3 | 77 of 255 | 2.59e-02 | -0.13 dB |
| 0.5 | 128 of 255 | 2.82e-02 | -0.50 dB |
| 0.7 | 179 of 255 | 7.59e-03 | 5.20 dB |

The sparsity check is less flattering than you might hope: 125 of 255 coefficients (49%) are needed for 99% of the energy, and 207 (81%) to keep the error under 1e-5. With only 255 samples, the ECG is compressible in the DCT but not very sparse.

In the plots, that shows. At 0.3 and 0.5 the three heartbeats are visible but buried in noise, and only at 0.7 do the R-peaks stand out clearly. The convergence curves tell a similar story: the 0.3 run stops by itself after 76 iterations (it can't select more columns than M - 1), while the 0.5 and 0.7 runs reach the 100-iteration limit with the residual still going down.

![Input ECG in time and DCT domain](results/input_ecg_time_and_dct.png)

![Reconstructed signals](results/reconstructed_signals.png)

![Convergence of OMP](results/convergence_behavior.png)

## What's in the repo

```
src/       compressive_sensing_omp.m (main script), my_dct.m, my_idct.m
data/      ECGData.mat
results/   plots from the run and the printed output
docs/      the full report (English)
```

`ECGData.mat` is the PhysioNet ECG collection as packaged by MathWorks [1]; it's about 70 MB. Only the first record, first 255 samples, is used.

## Running it

Open `src/` in MATLAB and run `compressive_sensing_omp`. The parameters sit at the top of the script: signal length `N`, iteration limit `t`, the vector of compression ratios, and the thresholds for the two sparsity measures. The Bernoulli matrix is random, so the exact numbers change a little from run to run; the ones above are from the run in the report.

## Reports

The project report is available in both English and Persian:

- [English Report](docs/report_en.pdf)
- [Persian Report](docs/report_fa.pdf)

The reports cover the signal model, the DCT and the two sparsity measures, the OMP derivation, the code walkthrough and the results.

## References

1. MathWorks, *physionet_ECG_data* GitHub repository. https://github.com/mathworks/physionet_ECG_data. Accessed Jan. 31, 2026.
2. "Stationary vs Non-Stationary Signals," *DSP Stack Exchange*. https://dsp.stackexchange.com/questions/30060/stationary-vs-non-stationary-signals. Accessed Jan. 31, 2026.
3. "What Is an Exact Measure of Sparsity," *DSP Stack Exchange*. https://dsp.stackexchange.com/questions/43249/what-is-an-exact-measure-of-sparsity. Accessed Jan. 31, 2026.
4. A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. Upper Saddle River, NJ, USA: Prentice Hall, 2009.
5. J. P, "Lecture 17: OMP," CS5140, University of Utah, lecture notes. https://users.cs.utah.edu/~jeffp/teaching/cs5140-S17/cs5140/L17-OMP.pdf
