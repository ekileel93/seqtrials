/* -------------------------------------------------------------------------- */
/* seqtrials: inverse-probability-of-treatment-weight (IPTW) estimation.       */
/*                                                                             */
/* This is the weight-estimation core of the %SEQBOOT macro from              */
/* analysis/incident_htn_pooled and analysis/inc_obesity_macro_60.sas,        */
/* run against a small synthetic sequential-trial-emulation dataset in the     */
/* shape %SEQBOOT expects (one baseline row per PATID x sqtr_n, sqvisit=0).    */
/* The variable names (iiswn, sqtr_n, ps0/ps1, s_iptw), the two PROC GENMOD    */
/* logistic models for the conditional vs. unconditional switch probability,   */
/* the PROC SQL merges, and the stabilized-weight formula are the author's.    */
/* -------------------------------------------------------------------------- */

/* synthetic baseline data (sqvisit=0): INSTI-switch status iiswn, sequential  */
/* trial number sqtr_n, and a few covariates used to model the switch.         */
data seqtrialdat;
    input PATID sqvisit sqtr_n iiswn agegp5n racegpn cigcatn sqtr_blbmi;
    datalines;
    1 0 0 1 3 0 1 30
    2 0 0 1 5 0 1 29
    3 0 0 1 5 0 0 21
    4 0 0 1 1 0 0 28
    5 0 0 0 5 0 0 30
    6 0 0 0 1 2 1 20
    7 0 0 1 1 2 0 24
    8 0 0 0 5 0 1 28
    9 0 0 1 2 0 0 25
    10 0 0 1 1 2 0 29
    11 0 0 1 5 1 1 27
    12 0 0 0 4 1 1 23
    13 0 0 1 2 0 1 28
    14 0 0 0 3 2 1 24
    15 0 0 0 1 0 1 22
    16 0 0 0 2 1 1 20
    17 0 0 0 1 2 1 25
    18 0 0 0 5 1 1 21
    19 0 0 0 3 1 0 20
    20 0 0 0 3 2 1 24
    21 0 0 1 3 0 1 25
    22 0 0 0 1 1 0 23
    23 0 0 1 2 2 0 26
    24 0 0 1 4 0 0 27
    25 0 0 1 3 0 1 33
    26 0 0 1 4 1 1 23
    27 0 0 1 2 0 0 30
    28 0 0 1 4 2 0 24
    29 0 0 0 2 1 1 29
    30 0 0 0 2 2 0 27
    31 0 0 1 5 1 1 26
    32 0 0 1 4 2 1 20
    33 0 0 1 2 1 0 21
    34 0 0 1 1 0 0 29
    35 0 1 0 1 1 0 21
    36 0 1 1 5 1 0 30
    37 0 1 1 3 2 1 27
    38 0 1 1 4 1 1 27
    39 0 1 1 2 0 1 31
    40 0 1 0 2 2 0 23
    41 0 1 1 5 1 0 31
    42 0 1 0 1 2 1 30
    43 0 1 1 3 2 1 34
    44 0 1 1 2 2 1 30
    45 0 1 0 2 0 1 31
    46 0 1 0 2 2 1 25
    47 0 1 1 1 1 1 24
    48 0 1 0 5 1 1 32
    49 0 1 1 3 1 0 23
    50 0 1 1 4 0 1 23
    51 0 1 1 5 0 1 34
    52 0 1 1 1 2 0 34
    53 0 1 0 2 1 0 26
    54 0 1 1 3 0 1 27
    55 0 1 0 1 2 0 22
    56 0 1 0 1 0 1 32
    57 0 1 0 5 2 1 30
    58 0 1 1 2 2 0 20
    59 0 1 0 1 2 0 26
    60 0 1 1 2 0 0 24
    61 0 1 1 5 0 1 24
    62 0 1 1 2 0 1 34
    63 0 1 0 5 2 1 33
    64 0 1 1 5 0 0 28
    65 0 1 0 4 0 0 32
    66 0 1 0 2 0 1 29
    67 0 2 1 5 0 1 30
    68 0 2 1 5 1 0 34
    69 0 2 0 2 0 1 20
    70 0 2 0 5 1 0 32
    71 0 2 0 1 1 1 29
    72 0 2 1 5 2 0 31
    73 0 2 0 5 2 1 28
    74 0 2 1 5 1 0 33
    75 0 2 1 4 0 1 27
    76 0 2 0 2 1 0 23
    77 0 2 1 1 0 1 22
    78 0 2 0 2 1 0 31
    79 0 2 0 4 1 0 30
    80 0 2 1 2 2 1 28
    81 0 2 1 4 0 1 25
    82 0 2 1 3 0 1 28
    83 0 2 0 1 1 1 28
    84 0 2 0 5 0 0 34
    85 0 2 1 1 0 1 24
    86 0 2 1 2 1 0 33
    87 0 2 0 3 1 0 28
    88 0 2 1 5 1 1 21
    89 0 2 0 2 1 0 24
    90 0 2 0 1 1 0 29
;
run;

data sqtrdat0;
    set seqtrialdat;
run;

data sqtrdat;
    set sqtrdat0;
    where sqvisit=0; /* baseline visit only, as in %SEQBOOT */
run;

/*****************************************************************/
/* ESTIMATE INVERSE PROBABILITY OF TREATMENT WEIGHTS            */
/*****************************************************************/

proc sort data=sqtrdat; by sqtr_n; run;

/* conditional probability of insti switch */
proc genmod data=sqtrdat desc;
    class iiswn sqtr_n / param=ref;
    model iiswn(event='1') = sqtr_n agegp5n racegpn cigcatn sqtr_blbmi
          / dist=bin link=logit;
    output out=proba predicted=ps1;
run;

/* unconditional probability of insti switch */
proc genmod data=sqtrdat desc;
    class iiswn sqtr_n / param=ref;
    model iiswn(event='1') = sqtr_n / dist=bin link=logit;
    output out=probu (keep=patid sqtr_n ps0) predicted=ps0;
run;

/* merge prediction estimates */
proc sql;
    create table iptwA (drop=PATID1 sqtr_n1) as
    select proba.*, probu.*
    from proba (rename=(PATID=PATID1 sqtr_n=sqtr_n1)) left join probu
    on proba.PATID1 eq probu.PATID and proba.sqtr_n1 eq probu.sqtr_n
    order by PATID, sqtr_n;
quit;

data iptw (keep=PATID sqtr_n s_iptw iiswn);
    set iptwA;
    /* stabilized inverse probability of treatment weights */
    s_iptw = ((iiswn*ps0) + ((1-iiswn)*(1-ps0))) / ((iiswn*ps1) + (1-iiswn)*(1-ps1));
run;

title "ASSESSING DISTRIBUTION OF WEIGHTS";
proc sort data=iptw; by sqtr_n; run;
proc freq data=iptw;
    by sqtr_n;
    tables iiswn / list missing;
run;

proc means data=iptw mean std nmiss min max p95 p99;
    var s_iptw;
    class sqtr_n;
run;
title;
