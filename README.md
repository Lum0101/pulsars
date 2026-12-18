# Pulsar simulation and detection pipeline

A C project that simulates a pulsar observed by a multi-channel radio telescope (interstellar dispersion + Gaussian noise), then **finds it back blindly**: dedispersion, FFT, harmonic-summing periodicity search, folding, period refinement and dispersion-measure scan.

## 1. Physical background

A pulsar emits short periodic broadband pulses. In the ionised interstellar medium, low frequencies are delayed more than high ones (**dispersion**):

$$
\Delta t(f) = K_{\mathrm{DM}}\ \mathrm{DM}\left(\frac{1}{f^2}-\frac{1}{f_{\mathrm{ref}}^2}\right),
\qquad K_{\mathrm{DM}} = 4148.8\ \mathrm{MHz^2\ pc^{-1}\ cm^3\ s}
$$

**Dedispersion** shifts each channel back by its delay and sums the channels: at the right DM the pulses add coherently (SNR gain $\sqrt{N_{\mathrm{CHANNEL}}}$ on the noise). The default DM (56.8) is that of the Crab pulsar.

## 2. Pipeline

```
generate ──► signal.csv ──► dedispersion ──► dedispersed.csv ──► dft ──► magnitudes.csv
                                                  │                          │
                                                  │                        search
                                                  │                          ▼
                                                  └──────► fold ◄──── candidates.csv
                                                            │
                                                  profiles/*.csv

signal.csv ──► dm_scan <k> ──► dm_snr.csv
```

| Program          | Role                                                                                                   | Output            |
| ---------------- | ------------------------------------------------------------------------------------------------------ | ----------------- |
| `generate`       | Dispersed multi-channel pulse train + Gaussian noise (fixed `SEED`)                                    | `signal.csv`      |
| `dedispersion`   | Dedisperses at the nominal DM, sums the channels                                                       | `dedispersed.csv` |
| `dft`            | Hann window + real-input radix-2 FFT (one complex FFT of size N/2)                                     | `magnitudes.csv`  |
| `search`         | Block-median noise normalisation, harmonic summing (h = 1, 2, 4, 8, 16), score $-\ln p$ corrected for the number of trials | `candidates.csv`  |
| `fold`           | Folds the series at $P = T_{\mathrm{obs}}/k$ for each candidate, profile SNR, refines the best period  | `profiles/*.csv`  |
| `dm_scan <k>`    | Scans DM 0–200; at each DM, dedisperses and folds at the period of candidate `k` (refined per DM)      | `dm_snr.csv`      |

Shared code:

| File                    | Content                                                                           |
| ----------------------- | --------------------------------------------------------------------------------- |
| `config.h`              | All parameters, derived quantities, file names, `channel_freq`, `channel_shift`   |
| `io_lib.h/.c`           | `Cand`, CSV readers (`read_series`, `read_candidates`), `close_out`               |
| `dedisp_lib.h/.c`       | `alloc_signal`, `free_signal`, `read_raw`, `dedisperse`                           |
| `fold_lib.h/.c`         | `Profile`, `fold`, `profile_snr`, `refine_period`, `write_profile`                |

Conventions: functions return 0 / -1; file errors go through `perror(path)`, other errors are `Error: ...`, non-fatal ones `Warning: ...`; programs return 0 / 1 and free everything through `goto cleanup`.

> `dft.c` keeps its historical name: it first contained an $O(N^2)$ DFT.

## 3. Build and run

```
make            # builds everything (-Wall -Wextra -Werror -std=c17, ASan + UBSan)
make run        # generate → dedispersion → dft → search → fold → dm_scan (k of the best candidate)
make clean
```

After any change in `config.h`: `make clean && make` (all programs depend on it).

Typical output on the default parameters:

```
h= 4  k= 124  P=0.033032 s  ...  SNR= 129.7
Refined candidate 0 (k=124): P = 0.03300564 s, SNR = 198.6
Best DM = 55.920 (SNR = 199.7), P = 0.03300564 s, nominal DM = 56.800
```

## 4. Parameters (`config.h`)

| Parameter         | Meaning                                                      | Default          |
| ----------------- | ------------------------------------------------------------ | ---------------- |
| `DT`              | Sampling time (s)                                            | 1e-3             |
| `N`               | Samples per channel = `N_UTIL` + `MAX_DELAY`                 | 4155             |
| `N_CHANNEL`       | Frequency channels                                           | 64               |
| `F_MIN`, `F_MAX`  | Band (MHz); `F_REF = F_MAX`                                  | 1200, 1500       |
| `DM`              | Injected dispersion measure                                  | 56.8             |
| `PERIOD`          | Injected period (s) → `PERIOD_INDEX` samples                 | 0.033 → 33       |
| `PULSE_SIGMA`     | Gaussian pulse std dev (samples)                             | 3.5              |
| `NOISE_AMPLITUDE` | Std dev of the Gaussian noise (override with `-D`)           | 1.0              |
| `SEED`            | Random seed                                                  | 42               |
| `MAX_DELAY`       | Delay across the band (samples, rounded up)                  | 59 (computed)    |
| `N_UTIL`          | Usable samples after dedispersion, **power of 2**            | 4096 (computed)  |
| `N_FOLD`          | Candidates kept by `search` and folded by `fold`             | 10               |
| `NBINS` (`fold_lib.h`) | Bins of the folded profile, keep ≲ P / DT              | 32               |

`N_UTIL = N − MAX_DELAY` must be a power of 2 (radix-2 FFT). It is checked at compile time: if you change `DM`, the band or `DT`, the compiler tells you how to set `N`.

$T_{\mathrm{obs}} = N_{\mathrm{UTIL}}\,\mathrm{DT}$ = 4.096 s, frequency resolution $1/T_{\mathrm{obs}} \approx 0.244$ Hz; a candidate in bin $k$ has period $P = T_{\mathrm{obs}}/k$ (true $k \approx 124.1$).

## 5. Method notes

- **Edge effects.** Reading channel `c` at `t + shift_c` is only valid for `t < N − MAX_DELAY`; the output is truncated to `N_UTIL` samples. `MAX_DELAY` is rounded up and `channel_shift` truncated, so no read goes out of range. The same `channel_shift` is used to generate and to dedisperse, so shifts match exactly.
- **Spectral leakage.** Hann window $w[n] = \tfrac12(1-\cos\tfrac{2\pi n}{N_{\mathrm{UTIL}}-1})$, after subtracting the *Hann-weighted* mean (the 0 Hz bin is then zero up to rounding).
- **Search score.** Power normalised by the block median (median / ln 2 = mean of exponential noise). Summing $h$ harmonics gives $\Gamma(h,1)$ noise, so $-\ln p = S - \ln\sum_{i<h} S^i/i!$, minus $\ln(\text{trials})$.
- **Profile SNR.** Off-pulse bins (circular distance > `PULSE_HALF` from the peak) give baseline and σ; $\mathrm{SNR} = \sum_{\text{on-pulse}}(\text{prof}-\text{baseline}) / (\sigma\sqrt{W})$.
- **Period refinement.** $P = T_{\mathrm{obs}}/(k + j\cdot 0.05)$, $|j| \le 10$, best SNR wins.
- **DM scan.** Step = DM that shifts the lowest channel by one sample, / 2 (≈ 0.48). The SNR(DM) peak is broad and flat, so the argmax is noisy: a bias of ~1 pc cm⁻³ is expected. Too many `NBINS` for the number of samples per period degrades it (empty bins).

## 6. Output files

| File              | Format                         |
| ----------------- | ------------------------------ |
| `signal.csv`      | `channel,i,amplitude`          |
| `dedispersed.csv` | `i,amplitude` (`N_UTIL` rows)  |
| `magnitudes.csv`  | `freq,magnitudes` (Hz, `N_UTIL/2+1` rows, unnormalised) |
| `candidates.csv`  | `h,k,score`                    |
| `profiles/profile_k<k>_h<h>.csv`, `profile_refined.csv` | `bin,value` |
| `dm_snr.csv`      | `dm,snr`                       |

## 7. Status

- [x] Dispersed multi-channel simulation with Gaussian noise
- [x] Dedispersion, Hann-windowed radix-2 FFT
- [x] Detection significance: noise normalisation, harmonic summing, $-\ln p$ score
- [x] Folding, profile SNR, period refinement
- [x] Dispersion measure scan
- [ ] **Real pulsar data** (GBT L-band filterbank, 96 channels, 72 µs, 4 bits, `fch1` = 1447.5 MHz, `foff` = −1 MHz). To do: convert to `signal.csv` (channel, i, amplitude); `channel_freq` assumes frequency *increases* with the channel index, whereas this file has channel 0 at the highest frequency; set `NBINS` from P / DT (≈ 128 for ~460 samples per period) and use a wide DM scan.

## References

- [ATNF Pulsar Catalogue](https://www.atnf.csiro.au/research/pulsar/psrcat/)
- Crab pulsar (B0531+21): DM ≈ 56.8 pc cm⁻³, P ≈ 33 ms
