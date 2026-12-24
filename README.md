# Squeezed-Light Photonics for Gravitational-Wave Astronomy

**Author:** Srikanth

## Overview
Ground-based laser interferometric gravitational-wave observatories—such as Advanced LIGO, Advanced Virgo, and KAGRA—are fundamentally constrained across most of their detection band (10 Hz to 5 kHz) by **quantum noise**. This noise arises from vacuum fluctuations entering the interferometer's dark port and splits into two competing regimes:
* **Quantum Radiation Pressure Noise (QRPN):** Dominates at low frequencies (\(\lesssim 70\text{ Hz}\)), where amplitude fluctuations exert stochastic forces on the suspended test masses.
* **Shot Noise:** Dominates at high frequencies (\(\gtrsim 100\text{ Hz}\)), where phase fluctuations limit readout precision.

This repository simulates quantum noise spectral density and sensitivity enhancement using **squeezed vacuum states**. It compares **frequency-independent squeezing** against **frequency-dependent squeezing** (achieved via an optical filter cavity) and quantifies how optical propagation and readout losses limit effective squeezing levels.

---

## Key Simulation Results

### 1. Quantum Noise Spectral Density (10 Hz – 5 kHz)
* **Unsqueezed Vacuum (Baseline):** Exhibits a minimum strain sensitivity floor near **\(\sim 3.8 \times 10^{-24}\text{ strain}/\sqrt{\text{Hz}}\)** around 80–100 Hz, bounded by QRPN at low frequencies and shot noise at high frequencies.
* **Frequency-Independent Squeezing:** Reduces high-frequency shot noise by **~ 6 dB** above 200 Hz, but amplifies low-frequency radiation pressure noise by up to **~ 11.4 dB** below 30 Hz due to Heisenberg uncertainty trade-offs.
* **Frequency-Dependent Squeezing:** Rotates the squeezing ellipse via a detuned filter cavity, achieving broadband quantum noise suppression of **~ 5.8 – 6.4 dB** across the entire 10 Hz – 5 kHz spectrum without sacrificing low-frequency sensitivity.

### 2. Optical Loss Degradation at 1 kHz
Evaluating effective measured squeezing against total optical loss (0% to 40%) for three initial squeezed light sources demonstrates how vacuum coupling rapidly erodes high-level squeezing:
* **6 dB Source:** Drops from **~ 6.4 dB** at 0% loss to **~ 4.0 dB** at 20% loss and **~ 2.3 dB** at 40% loss.
* **10 dB Source:** Drops from **~ 10.3 dB** at 0% loss to **~ 5.6 dB** at 20% loss and **~ 3.2 dB** at 40% loss.
* **15 dB Source:** Drops sharply from **~ 14.0 dB** at 0% loss to **~ 6.4 dB** at 20% loss and **~ 3.6 dB** at 40% loss—showing that at realistic interferometer loss budgets (20%–40%), high-gain sources converge toward similar effective noise reduction.

---

## Methodology & Physics Model
1. **Input-Output Formalism:** Models the interferometer transfer function for phase and amplitude quadratures, computing total quantum strain noise \(\sqrt{S_h(f)}\) across logarithmic frequency bins from 10 Hz to 5 kHz.
2. **Squeezing Quadrature Rotation:** Implements both static phase-squeezed injection and frequency-dependent quadrature rotation θ(f) modeled after a narrowband optical filter cavity matched to the interferometer's SQL transition frequency (~ 70–100 Hz).
3. **Lossy Channel Modeling:** Models optical losses (injection optics, Faraday isolators, mode-mismatch, and photodiode quantum efficiency) as a beam-splitter mixing the squeezed state with unsqueezed vacuum noise: \(V_{\text{out}} = (1 - \eta) e^{-2r} + \eta\).

---

## Repository Structure
```text
├── src/
│   ├── quantum_noise.py     # Shot noise, radiation pressure noise, and strain PSD calculations
│   ├── filter_cavity.py     # Frequency-dependent squeezing angle rotation model
│   └── loss_analysis.py     # Optical loss degradation curves for 6 dB, 10 dB, and 15 dB sources
├── results/
│   └── squeezing_curves.png # Quantum noise PSD, dB improvement, and optical loss plots
├── main.py                  # End-to-end simulation script and figure generator
└── requirements.txt         # Python dependencies (NumPy, SciPy, Matplotlib)
```


python main.py
```
