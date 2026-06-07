<div align="center">

![header](https://readme-typing-svg.demolab.com?font=Fira+Code&size=26&pause=1000&color=F5A623&center=true&vCenter=true&width=800&lines=🛰️+LEO+Satellite+Communication+Simulator;From+orbit+mechanics+to+bit+errors.;LDPC+·+OTFS+·+GNSS+ranging+·+Link+budget.)

```
███████╗ █████╗ ████████╗ ██████╗ ██████╗ ███╗   ███╗███╗   ███╗
██╔════╝██╔══██╗╚══██╔══╝██╔════╝██╔═══██╗████╗ ████║████╗ ████║
███████╗███████║   ██║   ██║     ██║   ██║██╔████╔██║██╔████╔██║
╚════██║██╔══██║   ██║   ██║     ██║   ██║██║╚██╔╝██║██║╚██╔╝██║
███████║██║  ██║   ██║   ╚██████╗╚██████╔╝██║ ╚═╝ ██║██║ ╚═╝ ██║
╚══════╝╚═╝  ╚═╝   ╚═╝    ╚═════╝ ╚═════╝ ╚═╝     ╚═╝╚═╝     ╚═╝
   LDPC · OTFS · T4B ranging · LEO link budget · ITU-R P.618
```

[![MATLAB](https://img.shields.io/badge/MATLAB-R2023a%2B-orange?style=flat-square&logo=mathworks)](https://www.mathworks.com/)
[![Standards](https://img.shields.io/badge/Standards-CCSDS_%7C_ITU--R_P.618-F5A623?style=flat-square)](#)
[![Domain](https://img.shields.io/badge/Domain-Satellite_Comms_%7C_Waveform_Design-blue?style=flat-square)](#)
[![Toolboxes](https://img.shields.io/badge/Toolboxes-SatComms_%7C_Comms_%7C_Signal_Processing-blueviolet?style=flat-square)](#)

</div>

---

A full-stack satellite link simulator that takes a 500 km sun-synchronous LEO satellite and asks the hard questions: *Can it talk to the ground? How reliably? What happens when it rains? Can a receiver find it in a sea of Doppler shifts?*

Four interconnected modules — each independently rigorous, together forming a complete picture of a real satellite communication chain.

---

## Modules

### 🔴 `SatComm.m` — Realistic LEO Link Budget

A MATLAB `satelliteScenario` object simulates an Earth Observation satellite in a 500 km, 97.4° SSO orbit over a full week, communicating with four polar ground stations across three continents.

**Orbit & link parameters (from source):**
- X-band downlink at **8.2 GHz**, QPSK modulation, rate-1/2 coding → **64 Mbps net**
- Satellite dish: 0.183 m, aperture efficiency 65% — Ground dish: 3.7 m
- TX power: 1.76 dBW; system losses modelled per station
- Eb/N₀ threshold: 2.3 dB (BER < 10⁻⁶) + 4 dB safety margin → `thSNR` computed automatically

**Dual-condition analysis:**
- Clear sky: G/T = 25 dB/K per station
- Rain: ITU-R P.618 `p618PropagationLosses()` — sky noise temperature `Tsky_rain` added to receiver noise → `GT_rain` recomputed per station

**Ground network:** Inuvik (Canada, 68.35°N) · Svalbard (Norway) · Awarua (New Zealand) · Troll (Antarctica)

**KPIs extracted per station:**
- Daily link availability (% time above Eb/N₀ threshold)
- Mean/max contact latency, mean daily capacity (Tbits/day), mean daily accesses

---

### 🟡 `TC_128_64.m` / `TM_2048_1024_Fast.m` — CCSDS LDPC Coding

Two LDPC decoders implemented from scratch and benchmarked via Monte Carlo:

**Telecommand (TC) link — `(128, 64)` LDPC, rate 1/2:**
- Normalized Min-Sum (NMS) belief propagation, Tanner graph explicitly constructed from `H`
- Up to 50 decoding iterations, damping factor α = 0.8

**Telemetry (TM) link — `(2048, 1024)` AR4JA LDPC, rate 1/2:**
- Full QPSK modulation chain (I/Q mapping, soft LLR computation)
- NMS decoder with punctured systematic bits; BER and BLER tracked vs. Eb/N₀

Both codes from the **CCSDS 131.0-B standard** — the same codes flying on real spacecraft.

---

### 🟢 `Ranging_Simulation.m` — GNSS Acquisition & PN Code Design

Models the acquisition stage of a GNSS-like receiver.

**PN code generation — Weighted-Voting Balanced Tausworthe (T4B, ν=4):**
- Six cascaded LFSRs with periods `[2, 7, 11, 15, 19, 23]` — combined code length = product ≈ 1M chips
- Combining rule: `sign(4·C1 + C2 − C3 − C4 + C5 − C6)`
- Circular autocorrelation validated: sharp main peak with near-zero sidelobes

**Acquisition pipeline:**
- IF signal at 10 MHz with Doppler-shifted carrier (+777.93 Hz offset)
- 2D Cross-Ambiguity Function (CAF) sweep over ±10 kHz Doppler search space
- Peak detection in delay-Doppler space → 3D surface + heatmap visualization

**`Spectrum_Estimation.m`:** Welch PSD of T4B code at baseband and after IF upconversion — confirms null-to-null bandwidth.

---

### 🔵 `OTFS_script.m` — Next-Gen Waveform for High-Doppler Channels

OTFS (Orthogonal Time Frequency Space) modulation designed for the fast-moving, high-Doppler environment a LEO satellite creates.

**Implementation details (from source):**
- 64×16 Delay-Doppler grid, 4-QAM modulation (`modSize=4`)
- Zak transform via normalized DFT matrix `Fn = dftmtx(N)/norm(dftmtx(N))`
- Channel: ETU model with Rayleigh fading; max UE speed 120 km/h → `ν_max = fc · (v_max/c)`
- **Detector:** LMMSE in the time domain
- BER vs. SNR over 5000 frames per operating point (`NFrame=5000`)

OTFS fundamentally outperforms OFDM in high-Doppler scenarios — this module benchmarks exactly that.

---

## Repository Structure

```
├── SatComm.m              # Full LEO scenario + link budget + KPIs
├── TC_128_64.m            # (128,64) LDPC TC decoder — Monte Carlo
├── TM_2048_1024_Fast.m    # (2048,1024) AR4JA TM decoder — optimized
├── TM_2048_1024_Slow.m    # Same — readable/reference version
├── 128_64_LDPCcode.mat    # Parity-check matrix for TC code
├── AR4JA2048.mat          # Generator + parity-check matrix for TM code
├── Ranging_Simulation.m   # T4B code gen, ACF, CAF acquisition
├── Spectrum_Estimation.m  # PSD analysis at baseband and IF
└── OTFS_script.m          # OTFS modulator, ETU channel, LMMSE detector
```

> `.mat` files must be in the MATLAB path before running the Coding scripts.

---

## Skills Demonstrated

- **Satellite systems engineering** — orbit selection, link budget, antenna sizing, rain margin
- **Channel coding** — belief propagation, NMS decoding, Tanner graphs, CCSDS standards
- **Spread spectrum & GNSS** — PN sequence design, T4B Tausworthe codes, ambiguity function
- **Modern waveform design** — OTFS, Delay-Doppler domain processing, LMMSE detection
- **Statistical simulation** — Monte Carlo BER/BLER estimation, ITU-R P.618 propagation
- **MATLAB** — Satellite Communications Toolbox, OOP scenario objects, signal processing

---

*M.Sc. Communications Engineering — Politecnico di Torino*
