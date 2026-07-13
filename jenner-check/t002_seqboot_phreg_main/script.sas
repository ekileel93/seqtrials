/* -------------------------------------------------------------------------- */
/* seqtrials: IPTW-weighted stratified Cox main model.                         */
/*                                                                             */
/* This is the "main model" of the %SEQBOOT macro from                        */
/* analysis/incident_htn_pooled: the proportional-hazards assessment plus the  */
/* weighted, sequential-trial-stratified Cox regression that produces the      */
/* hazard ratio for INSTI switch vs. no switch. It uses the author's variable  */
/* names (iiswn, sqtr_n, s_iptw, CNSR, sqtr_fuptime_interval_60), the          */
/* CNSR(1 2) competing-risk censoring codes (0=event, 1=administrative,        */
/* 2=death), ties=efron, STRATA sqtr_n, and WEIGHT s_iptw, run against a small */
/* synthetic weighted analysis dataset in the shape the macro builds.          */
/* -------------------------------------------------------------------------- */

/* synthetic weighted analysis file (post-IPTW), one baseline row per PATID.   */
/* CNSR: 0 = incident hypertension (event), 1 = administrative censoring,      */
/*       2 = competing risk (death). s_iptw = stabilized treatment weight.     */
data macrodat;
    input PATID sqtr_n iiswn CNSR sqtr_fuptime_interval_60 s_iptw;
    datalines;
1  0 1 0 12  1.18
2  0 0 1 24  0.94
3  0 1 0 8   1.07
4  0 0 2 30  0.88
5  1 1 0 15  1.26
6  1 0 0 28  1.01
7  1 1 2 20  0.79
8  1 0 0 10  1.33
9  1 1 1 26  0.96
10 1 0 0 22  1.04
11 2 1 0 9   1.12
12 2 0 1 27  0.91
13 2 1 0 14  1.21
14 2 0 2 19  0.85
15 2 1 0 11  1.09
16 2 0 0 25  1.00
;
run;

/* assess proportional hazards */
title "ASSESSING PROPORTIONAL HAZARDS";
proc phreg data=macrodat;
    class iiswn (ref='0') / param=ref;
    model sqtr_fuptime_interval_60*CNSR(0) = iiswn;
    assess PH;
run;
title;

/* main effects model: weighted by IPTW, stratified by sequential trial */
proc phreg data=macrodat;
    ods output ParameterEstimates=p_ests_main;
    class iiswn (ref='0') / param=ref;
    model sqtr_fuptime_interval_60*CNSR(1 2) = iiswn / ties=efron; /* 0=event, 1=admin censor, 2=competing risk */
    strata sqtr_n;    /* separate baseline hazard per sequential trial */
    weight s_iptw;    /* inverse probability of treatment weights      */
    id PATID;
run;

/* hazard ratio for the effect of INSTI switch vs. no switch */
data results;
    set p_ests_main;
    HR = exp(Estimate);
    label HR = "Hazard ratio for the effect of INSTI switch vs no switch";
run;

title "HR FOR HYPERTENSION - OVERALL";
proc print data=results noobs label;
    var Parameter Estimate HR;
run;
title;
