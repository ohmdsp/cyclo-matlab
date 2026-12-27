# Cyclostationary Processing

MATLAB code for the basics of cyclostationary processing: the cyclic autocorrelation, the cyclic spectrum (spectral correlation), the spectral coherence, and a search for unknown symbol rates.

Full explanation: [Intro to Cyclostationary Processing](https://ohmdsp.github.io/intro-to-cyclostationary-processing/).

![Cyclic autocorrelation and cyclic spectrum of BPSK](bpsk.png)

BPSK at 128 symbols per second. The curves in the back, at α = 0, are the ordinary autocorrelation and power spectrum.

## Getting started

Run `cyclo_bpsk_demo.m`. No toolboxes are needed. The code also runs in Octave.

| Script | What it shows |
| --- | --- |
| `cyclo_bpsk_demo.m` | All of the basic tools on one BPSK signal |
| `cyclo_fsk_demo.m` | The same for binary FSK |
| `cyclo_overlap_demo.m` | Two signals on the same frequency, separated by symbol rate |
| `cyclo_fdm_test.m` | Eight simulated FSK signals side by side, sorted by symbol rate |
| `cyclo_test.m` | Checks the functions against known answers |

| Function | Purpose |
| --- | --- |
| `scf_tsm.m` | The main calculation. Most of the functions below use it |
| `ralpha_1d.m`, `ralpha_2d.m` | Cyclic autocorrelation |
| `cyclospec_1d.m`, `cyclospec_2d.m` | Cyclic spectrum |
| `cyclo_coherence_1d.m`, `cyclo_coherence_2d.m` | Spectral coherence |
| `cyclo_search.m` | Looks for unknown cyclic frequencies |
| `cyclodetect_ts.m` | Cyclic spectrum with a fine frequency axis, time smoothing |
| `cyclodetect_fs.m` | The same with frequency smoothing |
| `bpskgen.m`, `fskgen.m` | Test signals |

For the conjugate cyclic spectrum, use `conj(x)` as the second signal:

```matlab
cyclospec_1d(fs,2*fc,M,1,1,x,conj(x));
```

## Things to watch

- The resolution in α is about one over the length of the whole signal. A search needs steps of half that or less.
- `M` is the number of blocks averaged. More blocks give less noise but coarser frequency resolution.
- Leave `L` at 1 unless the signal isn't coherent for its whole length.

## References

1. W. A. Gardner, *Statistical Spectral Analysis: A Nonprobabilistic Theory*, Prentice Hall, 1988.
2. W. A. Gardner, "Exploitation of Spectral Redundancy in Cyclostationary Signals," *IEEE Signal Processing Magazine*, April 1991.
