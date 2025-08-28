# SPS Histogram Rating Application

## Overview
Interactive ROOT-based GUI application for rating Single Photon Sensor (SPS) histograms with randomly generated parameters.

## Files
- `integrated_sps_app.C` - Main GUI application with histogram generation and rating functionality
- `launch_app.C` - Simple launcher script for the application
- `sps_hist.C` - Original SPS analysis with generalized Poisson function
- `sps_fit.C` - SPS fitting functions
- `sps_fit.h` - Header file for SPS fitting

## Usage
```bash
root -l launch_app.C
```

## Application Features
- **Parameter Generation**: Randomly varies σ_gain (0.5-6.0), σ_0 (0.3-3.0), μ_p (0.1-3.5)
- **Fixed Parameters**: λ=0.08, Gain=8.0, μ₀=60.0, Events=9000, Peaks=7
- **Batch Generation**: Creates 25 histograms per parameter set
- **Interactive Rating**: Rate entire parameter sets as GOOD/BAD
- **Navigation**: Browse through all 25 histograms before rating
- **Export**: Results saved to `sps_rating_results.csv`

## Workflow
1. Click "Generate New Batch" → Creates 25 histograms with same parameters
2. Use "Next Histogram" to browse through the 25 histograms
3. Click "GOOD" or "BAD" to rate the parameter set and move to next set
4. Click "Export Results" to save ratings to CSV

## Output
- `sps_rating_results.csv` - Parameter sets with ratings (appended across sessions)