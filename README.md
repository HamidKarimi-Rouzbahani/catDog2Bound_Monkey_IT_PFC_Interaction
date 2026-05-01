# catDog2Bound_Monkey_IT_PFC_Interaction
Dynamic Reversal of IT-PFC Information Flow Orchestrates Visual Categorization Under Perceptual Uncertainty
This repository contains the MATLAB code used for the analyses reported in the paper:

> *Authors: Zahra Abouhadi, Hamid Karimi-Rouzbahani
>
> Please cite as: Abouhadi, Z., & Karimi-Rouzbahani, H. (2025). Dynamic Reversal of IT-PFC Information Flow Orchestrates Visual Categorization Under Perceptual Uncertainty. bioRxiv, 2025-12.


This repository contains the complete MATLAB analysis pipeline for our paper on how the brain dynamically routes information between the inferotemporal cortex (IT) and prefrontal cortex (PFC) during visual categorization under ambiguity.

**What we did:**  
Monkeys performed a delayed match‑to‑category task with two orthogonal category schemes. Single‑neuron activity from IT and PFC were recorded simultaneously. Using representational similarity analysis (RSA), we tracked how 10 different types of information (e.g., stimulus identity, category, scheme, certainty) were encoded over time in each area.

**What this code does:**  
- Builds neural representational similarity matrices (RSMs) from spiking data (100‑ms sliding windows, 5‑ms steps).  
- Compares neural RSMs against 10 conceptual models (binary and non‑binary).  
- Quantifies recurrence of specific information within each area.  
- Computes representational connectivity analysis (RCA) to measure directed feed‑forward and feedback information flow (5–150 ms delays).

The code is structured to be modular, with helper functions. All parameters are adjustable for other time alignments (cue, response). Permutation tests to assess statistical significance are included in steps 2,3, and 4.  





## Requirements
- MATLAB R2020a or later (code may work on older versions but tested on 2020a)
- No additional toolboxes required (uses built-in functions only)
- Operating system: Windows, macOS, or Linux (MATLAB must be able to read `.mat` files)

## Data format and preparation
**Important:** The raw neural data (79 `.mat` files from two monkeys) are **not** included in this repository due to privacy and institutional restrictions. 


## Usage
The analysis pipeline consists of **five main scripts** executed in order.



Step 1: Generate neural RSMs
>> A1_generating_neural_RDMs.m

What it does:
•	Loads the 79 raw data files (one by one)
•	Extracts spike counts for 28 stimuli × 2 schemes = 56 conditions
•	Uses a sliding window (100 ms width, 5 ms step) aligned to sample onset
•	Z scores each neuron’s activity across conditions
•	Computes Spearman correlation between all condition pairs → 56×56 RSM per time point
•	Saves two .mat files:
o	RSM_IT_sample_aligned.mat – IT population RSMs (time points × 1540 upper triangle elements)
o	RSM_PFC_sample_aligned.mat – PFC population RSMs

Step 2: Compute information Representations (coding)
>> A2_Information_Coding.m

 What it does:
•	Loads the RSMs from Step 1
•	Generates all 10 conceptual model RSMs (Schemes, Exemplars, Cats/Dogs, Gocs/Tads, Morphs, Geometries, Far/Close to Boundary, Relevant/Irrelevant Categories, Reaction Time)
•	For each model, computes Pearson correlation between neural RSV (upper triangle) and model RSV at each time point
•	For Relevant/Irrelevant Categories, partials out the Schemes model using partialcorr
•	Saves results as .mat files with names like:
o	SampleOn_RelevantCategories_IT_100.mat (vector of correlations over time)
o	SampleOn_RelevantCategories_PFC_100.mat
o	(Similar for all models)
•	For each time point, shuffles condition labels 1000 times and recomputes model correlations
•	Produces a null distribution; in each iteration, counts as significant if true value > shuffled value 
•	Saves significancy values: Significant_RelevantCategories_IT.mat, etc.

Step 3: Recurrence of representations
>> A3_Recurrence_of_Information.m

What it does:
•	Implements Equation 1 (partial correlation between current RSV and model, controlling for past RSV at lag T)
•	T is integrated from sample onset to current time (cumulative)
•	Permutation test with 1000 shuffles at each time point
•	Saves recurrence values and significance masks for IT and PFC (e.g., Recurrence_IT_RelevantCategories.mat)

Step 4: Representational Connectivity Analysis (RCA)
>> A4_Model_Based_RCA.m

What it does:
•	Implements Equations 2 and 3 for feed forward (IT→PFC) and feedback (PFC→IT) flow
•	Considers delays T from 5 to 150 ms (in steps of 5 ms)
•	Permutation test (1000 shuffles) to determine significant flows
•	Saves results as .mat files: RCA_FeedForward_RelevantCategories.mat, etc.




