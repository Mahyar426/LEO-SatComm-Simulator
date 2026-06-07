# 🛰️ LEO Satellite Communication System — End-to-End Design & Analysis

> **From orbit mechanics to bit errors** — a full-stack satellite link simulator built in MATLAB, covering channel coding, GNSS ranging, waveform design, and real-world LEO scenario modeling across a global ground station network.

---

## What This Is

A comprehensive simulation suite that takes a 500 km sun-synchronous LEO satellite and asks the hard questions: *Can it talk to the ground? How reliably? What happens when it rains? Can a receiver find it in a sea of Doppler shifts?*

Four interconnected modules — each independently rigorous, together forming a complete picture of a real satellite communication chain.

---

## The Stack

**Language:** MATLAB + Satellite Communications Toolbox · Signal Processing Toolbox · Communications Toolbox

**Standards:** CCSDS 131.0-B (TM/TC LDPC codes) · CCSDS 414.1-B (ranging waveforms) · ITU-R P.618 (rain attenuation)

---

## Modules

### 🔴 `Sat_Scenario/` — Realistic LEO Link Budget

The centerpiece. A MATLAB `satelliteScenario` object simulates an Earth Observation satellite in a 500 km, 97.4° inclined SSO orbit over a full week, communicating with four polar ground stations across three continents.

**What's modeled:**
- X-band downlink at 8.2 GHz with QPSK modulation and rate-1/2 coding (64 Mbps net)
- Full Gaussian antenna patterns (0.183 m satellite dish, 3.7 m ground dishes)
- **Dual-condition analysis:** clear sky vs. rain attenuation via ITU-R P.618 propagation model
- Per-station Eb/N₀ margin tracking against a hard BER < 10⁻⁶ threshold

**Ground network:** Inuvik (Canada), Svalbard (Norway), Awarua (New Zealand), Troll (Antarctica)

**KPIs extracted per station and network aggregate:**
| Metric | Computed |
|---|---|
| Daily link availability | % of time above SNR threshold |
| Mean / max contact latency | Inter-pass gap statistics |
| Mean daily capacity | Tbits/day under clear sky |
| Mean daily accesses | Passes per station per day |

---

### 🟡 `Coding/` — LDPC Channel Coding via Monte Carlo

Two LDPC decoders implemented from scratch and benchmarked through Monte Carlo simulation:

**Telecommand (TC) link** — `(128, 64)` LDPC code, rate 1/2
- Normalized Min-Sum (NMS) iterative belief propagation decoder
- Tanner graph explicitly constructed from parity-check matrix `H`
- Up to 50 decoding iterations with damping factor α = 0.8

**Telemetry (TM) link** — `(2048, 1024)` AR4JA LDPC code, rate 1/2
- Full QPSK modulation chain (I/Q mapping, soft LLR computation)
- NMS decoder with punctured systematic bits
- BER and BLER tracked vs. Eb/N₀ under AWGN

Both codes are from the CCSDS standard — the same codes flying on real spacecraft.

---

### 🟢 `Ranging/` — GNSS Acquisition & Pseudorandom Code Design

Models the acquisition stage of a GNSS-like receiver — finding a satellite's signal in time and frequency when you don't know either.

**PN code generation:** Weighted-Voting Balanced Tausworthe sequence (T4B, ν=4), built from six cascaded linear feedback shift registers with periods [2, 7, 11, 15, 19, 23]. The combined code length is their product — over 1 million chips.

**Acquisition pipeline:**
1. Code autocorrelation analysis (circular, baseband and IF)
2. IF signal generation at 10 MHz with Doppler-shifted carrier (≈778 Hz offset)
3. 2D Cross-Ambiguity Function (CAF) sweep over a ±10 kHz Doppler search space
4. Peak detection in delay-Doppler space, visualized as a 3D surface and top-down heatmap

**Spectrum analysis** (`Spectrum_Estimation.m`): Welch PSD estimation of the T4B code at baseband and after IF upconversion — confirms null-to-null bandwidth before transmission.

---

### 🔵 `OTFS/` — Next-Gen Waveform for High-Mobility Channels

OTFS (Orthogonal Time Frequency Space) modulation — the waveform designed for exactly the kind of fast-moving, high-Doppler environment a LEO satellite creates.

- 64×16 Delay-Doppler grid with 4-QAM modulation
- Zak transform implemented via normalized DFT matrix (Fn)
- Channel: Extended Typical Urban (ETU) model with Rayleigh fading, delay and Doppler taps
- **Detector:** LMMSE in the time domain — optimal linear receiver for the DD channel
- BER vs. SNR curve generated over 5000 frames per operating point

OTFS fundamentally outperforms OFDM in high-Doppler scenarios — this module benchmarks exactly that.

---

## Repository Structure

```
├── Sat_Scenario/
│   └── SatComm.m              # Full LEO scenario + link budget + KPIs
├── Coding/
│   ├── TC_128_64.m            # (128,64) LDPC TC decoder — Monte Carlo
│   ├── TM_2048_1024_Fast.m    # (2048,1024) AR4JA TM decoder — optimized
│   ├── TM_2048_1024_Slow.m    # Same — readable/reference version
│   ├── 128_64_LDPCcode.mat    # Parity-check matrix for TC code
│   └── AR4JA2048.mat          # Generator + parity-check matrix for TM code
├── Ranging/
│   ├── Ranging_Simulation.m   # T4B code gen, ACF, CAF acquisition
│   └── Spectrum_Estimation.m  # PSD analysis at baseband and IF
└── OTFS/
    └── OTFS_script.m          # OTFS modulator, ETU channel, LMMSE detector
```

---

## Skills Demonstrated

- **Satellite systems engineering** — orbit selection, link budget, antenna sizing, rain margin
- **Channel coding** — belief propagation, NMS decoding, Tanner graphs, CCSDS standards
- **Spread spectrum & GNSS** — PN sequence design, ambiguity function, acquisition theory
- **Modern waveform design** — OTFS, Delay-Doppler domain processing, LMMSE detection
- **Statistical simulation** — Monte Carlo BER estimation, ITU-R propagation modeling
- **MATLAB** — Satellite Communications Toolbox, signal processing, OOP scenario objects

---

## Tools & Environment

- MATLAB R2023a or later
- Satellite Communications Toolbox
- Communications Toolbox
- Signal Processing Toolbox

> `.mat` files (parity-check matrices) must be in the MATLAB path before running the Coding scripts.

---

*Academic project — Softer Defined Telecommunications, MSc Communications Engineering*
