# Temporal-Non-Local-Means-Filtering-for-rsfMRI-data
Implementation and evaluation of a temporal Non-Local Means (tNLM) filter for resting-state fMRI preprocessing and functional connectivity analysis.

## Overview

This project focused on the implementation and evaluation of a temporal Non-Local Means (tNLM) filtering approach for resting-state functional MRI (rs-fMRI) preprocessing.

The main objective was to investigate whether temporal denoising using a tNLM filter could improve functional connectivity analysis compared to the conventional Gaussian smoothing approach commonly used in fMRI preprocessing workflows.

## Background

Resting-state fMRI analysis is sensitive to different sources of noise and artifacts that can affect the reliability of functional connectivity measurements. Traditional Gaussian smoothing is widely used during preprocessing; however, alternative denoising approaches may help preserve relevant temporal and spatial information.

This project explored the application of a temporal Non-Local Means filter as an alternative preprocessing method.

## Objectives

- Implement a temporal Non-Local Means (tNLM) filtering approach for resting-state fMRI data.
- Integrate the filtering method into an existing neuroimaging preprocessing workflow.
- Compare the impact of Gaussian filtering and tNLM filtering on functional connectivity results.
- Evaluate differences using graph analysis metrics.

## Methodology

The study was performed using resting-state fMRI data from 46 participants:

- 23 patients with Essential Tremor
- 23 healthy controls

The datasets were processed using the CONN toolbox, applying two different preprocessing approaches:

1. Standard Gaussian filtering.
2. Temporal Non-Local Means (tNLM) filtering.

Functional connectivity analysis and graph-based metrics were then used to compare the results obtained with both approaches.

## Results

The evaluation showed comparable functional connectivity results between Gaussian filtering and temporal Non-Local Means filtering.

Although no significant differences were observed in this dataset, the study demonstrated the feasibility of applying tNLM filtering within rs-fMRI preprocessing workflows and highlighted its potential for further investigation with larger datasets.

## Technologies

- Python
- CONN Toolbox
- Resting-state fMRI analysis
- Functional connectivity analysis
- Image processing

## Project Information

**Master's Thesis**  
Master's Degree in Computer Vision

**Research topic:** Medical image processing and neuroimaging analysis
