# seqtrials
SAS code for implementing sequential target trial emulation to evaluate treatment strategies using longitudinal trial data.

This repository provides example code to estimate the effect of switching to an INSTI-based antiretroviral therapy regimen (vs. not switching) on incident hypertension. The approach emulates a series of sequential target trials using data from the Randomized Trial to Prevent Vascular Events in HIV (REPRIEVE), which collected standardized data at annual study visits.

The code demonstrates how to:
- Construct sequential trials aligned on a common time zero
- Define treatment strategies and eligibility criteria
- Handle time-updated exposures and outcomes
- Estimate treatment effects across pooled trials

Reference paper: 

Kileel EM, Malvestutto CD, Zanni MV, Davies-Smith E, Fichtenbaum CJ, Lake JE, et al. Risk of obesity, diabetes, hypertension, and major adverse cardiovascular events after a switch to an integrase inhibitor: a target trial emulation in REPRIEVE. Lancet HIV. 2026 Mar 27:S2352-3018(25)00354-6. doi:10.1016/S2352-3018(25)00354-6.

Correspondence: Emma Kileel (emma_kileel@hms.harvard.edu), Heather Ribaudo (ribdaudo@sdac.harvard.edu) 
