# Dynamic Modelling and Conceptual Design of an Aerobic Membrane Bioreactor (MBR)

This repository contains the MATLAB models, figures, and report for the conceptual design of a membrane bioreactor treating 150,000 m³/d municipal wastewater in Morocco, with seasonal influent variations during the olive harvest period.

The project includes:
- Dynamic modelling of COD, biomass, dissolved oxygen (DO) and transmembrane pressure (TMP)
- Parameter optimisation (HRT, SRT, critical flux, aeration intensity)
- Membrane sizing under N−1 operability
- Economic comparison of different tank numbers (CAPEX + OPEX over 10 years)
- Critical review and qualitative control strategy

---

## Key Results

- **Optimised operating point:**
  - HRT = **1.1 days**
  - SRT = **22 days**
  - Critical flux = **28 L m⁻² h⁻¹**
  - Gassing rate = **0.04 m s⁻¹**

- **Performance:**
  - Effluent COD always < **100 mg/L**
  - Biomass peaks at **≈18 g/L**, below the 20 g/L limit
  - DO never drops below **≈4 mg/L** (limit 2 mg/L)
  - TMP remains well below 0.2 bar (max ≈0.1 bar)

- **Sizing & layout:**
  - Required membrane area: **≈212,053 m²**
  - Installed membrane area (N−1 online): **≈242,918 m²**
  - ≈**540 modules** (450 m² each)
  - **8 tanks** selected (cost optimum)
  - Volume per tank: **20,625 m³** (≈75 m × 55 m × 5 m depth)

- **Economics:**
  - OPEX changes little with tank number
  - 10-year total cost is minimised at **N = 8** tanks

---

## Repository Structure

```text
Report/      # Full PDF design report
MATLAB/      # MATLAB scripts / live script for dynamic model and costing
Figures/     # Key plots (dynamic profiles, cost curves, CAPEX breakdown)
index.html   # Simple GitHub Pages project overview
README.md

How to Run the MATLAB Model
Open MATLAB.
Add the MATLAB/ folder to your path.
Run MATLAB_FD_W8_loop-3.m (or the corresponding .mlx live script, if you keep it).
The script simulates 365 days of operation and generates the main figures used in the report.

## Key Figures
Dynamic behaviour of substrate (S), biomass (X), dissolved oxygen (O) and TMP over one year.


10-year total cost and CAPEX breakdown as a function of number of membrane tanks.

## Report
The full technical report is available at:
Report/MBR_Project_Report.pdf
