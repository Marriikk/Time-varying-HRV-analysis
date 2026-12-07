## Time-varying-HRV-analysis
MATLAB code for time-varying heart rate variability analysis based on the research paper: Rissanen et al. "NREM-related parasympathetic and REM-related sympathetic activations intensify towards end of sleep in healthy individuals" (accepted for publication)

The example script interpolates RR intervals, detrends the signal, and
uses a Kalman smoothing algorithm to estimate time-varying spectral
measures. The methods are based on previously published research, which are cited in the source code

## Contents
- `run_example.m` — example analysis and plots
- `Kalman_smoothing_algorithm.m` — function for time-varying spectral
  estimation
  
## Requirements
- MATLAB

## Running the example

1. Open MATLAB and set the repository folder as the current folder, or
   add it to the MATLAB path.
2. Make sure the required input `.mat` files are available in the expected
   location.
3. Run the example script.

The script interpolates the RR intervals at 4 Hz, detrends the signal,
runs the Kalman smoothing algorithm, and plots the RR intervals and
time-varying HRV measures.

## Outputs of Kalman Smoothing algorithm

The function estimates a time-varying power spectral density and returns
LF power, HF power, the LF/HF ratio, and normalized LF and HF power.
The example script plots the RR intervals and selected HRV measures.

## Method references

The code is based on the research methods cited in the source code.

## Limitations

This code is provided for research use. Users should assess whether the
preprocessing choices and parameter values are appropriate for their
data and research question. The example settings may not be suitable
for every dataset.
