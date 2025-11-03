/******************************************************************************/
/* PROD PROGRAM:    /home/reprieve/POOLED/final/instiwtg_switch_main/programs/tables_figures/inc_obesity_macro_60.sas
/* WORK PROGRAM:    /home/reprieve/POOLED/final/instiwtg_switch_main/programs/tables_figures/working/inc_obesity_macro_60.sas
/* 
/* RISK ASSESSMENT: LOW
/* DOCUMENT ID:     PROG.10083.v4
/* 
/* PURPOSE:         Estimate the risk of incident obesity by INSTI switch status using sequential trial emulation. 
/* 
/* SOURCE PRGM:     none
/* INPUT:           
/* OUTPUT:          
/* MACROS USED:     none
/* EXEMPTIONS:      none
/* 
/* AUTHOR:          Emma Kileel
/* CREATION DATE:   25MAR2025
/* 
/* NOTES:           This program was updated by VF to incorporate parallel processing to improve runtime 
/* MODIFICATIONS:   none
/******************************************************************************/
%let progname=%get_prog_name();

/* STUFF FOR PARALLEL PROCESSING */
%let rc= %sysfunc(grdsvc_enable(_all_, resource=SASAPP)) ;
options autosignon ;
%let SHAREPATH = %sysfunc(pathname(work));

** OUTPUT FILES ;
ods listing gpath="&OUTFIG./&progname" style=styles.arial8;
filename rtf1 "&OUTTAB./mean_iptw_ob.rtf";
filename rtf2 "&OUTTAB./num_switchers_ob.rtf";

%winpath(unixpath=&OUTFIG./&progname, drive=R, mapping=/home/reprieve/POOLED/);

filename rtf1 "&OUTTAB./&PROGNAME..rtf";


%macro seqboot (INDAT=, OUTDAT=, WEIGHTVARS=, OUTCOME=, FUPTIME=, WHEREVAR=, WHEREVAL=, CNTRLFOR=, CNTRLREF=, PHIMG=, NBOOT=, TITLE=);
    
    /**********************************************************************************************************************/
    /**********************************************************************************************************************/

    data sqtrdat0; 
        set &INDAT;
    run;

    data sqtrdat;
        set sqtrdat0;

        where sqvisit=0; /* need two seperate data steps to allow this where statement bc there is a where statement in the last macro call */
        
    run; 

    /*****************************************************************/
    /* ESTIMATE INVERSE PROBABILITY OF TREATMENT WEIGHTS */ 
    /*****************************************************************/

    ODS LISTING EXCLUDE ALL; 

    proc sort data=sqtrdat; by sqtr_n; run; 

    /* conditional probability of insti switch */ 
    proc genmod data=sqtrdat desc; 
        /*by sqtr_n; */
        class iiswn  sqtr_n  / param=ref; 
        model iiswn(event='1') = &WEIGHTVARS / dist=bin link=logit; 
        output out=proba predicted=ps1; 
    run; 

    /* unconditional probability of insti switch */ 
    proc genmod data=sqtrdat desc; 
        /*by sqtr_n;*/
        class iiswn  sqtr_n / param=ref; 
        model iiswn(event='1') = sqtr_n  / dist=bin link=logit; 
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
        
        /* calculating stabilitzed inverse probability weights */
        s_iptw = ((iiswn*ps0) + ((1-iiswn)*(1-ps0))) / ((iiswn*ps1) + (1-iiswn)*(1-ps1));

    run; 

    ODS LISTING SELECT ALL; 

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



    /* merge weight data with full data */ 
    proc sql;
        create table macrodat0 (drop=PATID1 sqtr_n1 iiswn1) as 
        select sqtrdat.*, iptw.*
        from sqtrdat 
        left join iptw (rename=(PATID=PATID1 sqtr_n=sqtr_n1 iiswn=iiswn1))
        on sqtrdat.PATID = iptw.PATID1 and sqtrdat.sqtr_n = iptw.sqtr_n1
        order by PATID, sqtr_n; 
    quit; 


    /**********************************************************************************************************************/
    /**********************************************************************************************************************/

    ODS LISTING EXCLUDE ALL; 

    /*****************************************************************/
    /* NOW ESTIMATE MAIN MODEL */ 
    /*****************************************************************/

    data macrodat (keep=PATID CNSR &OUTCOME &WEIGHTVARS &FUPTIME &WHEREVAR &CNTRLFOR sqtr_n iiswn s_iptw); /* subsetting dataset down for efficiency */ 
        set macrodat0;
    run; 

    title "First 50 obs in macrodat";
    proc print data=macrodat (obs=50) heading=horizontal noobs label;
    run cancel;
    title; 

    ODS LISTING SELECT ALL; 

    /* assess proportional hazards */
    title "ASSESSING PROPORTIONAL HAZARDS";
    ods graphics on / imagename="&PHIMG"; 
    proc phreg data=macrodat; 
        class iiswn (ref='0') / param=ref; 
        model &FUPTIME*&OUTCOME(0) = iiswn ; 
        assess PH; 
    run; 
    title;

    ODS LISTING EXCLUDE ALL; 

    /* main model */ 
    %if %length (&cntrlfor)>0 %then %do; 
        proc phreg data=macrodat; 
            ods output ParameterEstimates=p_ests_main; 
            class iiswn (ref='0') &cntrlfor (ref="&cntrlref") / param=ref; 
            model &FUPTIME*CNSR(1 2) = iiswn &cntrlfor / ties=efron; /* code 0 is event, 1 administrative censoring, and 2 competing risk (death) */ 
            strata sqtr_n; 
            weight s_iptw; 
            id PATID; 
        run; 
    %end; 


    %else %do; 
        proc phreg data=macrodat; 
            ods output ParameterEstimates=p_ests_main; 
            class iiswn (ref='0') / param=ref; 
            model &FUPTIME*CNSR(1 2) = iiswn / ties=efron; /* code 0 is event, 1 administrative censoring, and 2 competing risk (death) */
            strata sqtr_n; 
            weight s_iptw; 
            id PATID; 
        run; 
    %end;;


    /**********************************************************************************************************************/
    /**********************************************************************************************************************/
    /* BOOTSTRAP CODE TO GET AN OVERALL ESTIMATE POOLED ACROSS ALL SEQUENTIAL TRIALS */ 

    /* the macro seqboot creates empirical bootstraps for sequential emulated target trials
    given a specified input dataset (idsn) and a specified number of bootstrap samples (nboot) */ 

    /* the bootstraps randomly select with replacement N individuals from the original study sample */ 
    /* the analysis is then re-run using every eligible target trial for each of the selected individuals */ 

    /* currently, the analysis assumes a constant risk ratio over time and over trials */ 

    /* create dataset for macro */ 
    proc sort data=macrodat out=bootset; 
    by patid sqtr_n; 
    run; 

    /* count number of unique emulated trial participants */ 
    data bootset; 
        set bootset end = _end_; 
        by patid; 

        retain _id; 

        if _n_ = 1 then _id=0; 
        if first.patid then do; 
            _id = _id+1; 
        end; 

        if _end_ then do; 
            call symput("nids", trim(left(_id))); 
        end; 

    run; 
    

    /* create a list of patids to bootstrap */ 
    data ids; 
        do bsample = 1 to &nboot; 
            do _id = 1 to &nids; 
                if      bsample < 125 then runsample=1;
                else if bsample < 250 then runsample=2;
                else if bsample < 375 then runsample=3; 
                else                       runsample=4;  
                output; 
            end; 
        end; 
    run; 


    proc surveyselect data=ids 
                      method=urs 
                      n=&nids 
                      seed=1234 
                      out=_idsamples (keep=bsample _id runsample numberhits where=(numberhits>0))
                      outall noprint; 
                      strata bsample; 
    run; 

    title "First 10 obs in _idsamples";
    proc print data=_idsamples (obs=10) heading=horizontal noobs label;
        where numberhits>1; 
    run cancel;
    
    
    %do run = 1 %to 4;  
        title "Bootstrap number &run"; 

        /* pull new dataset for bootstrap sample */ 

        proc sql; 
            create table bootsample&run as 
            select * 
            from _idsamples (where=(runsample=&run) rename=(_id=_ida)) 
            left join bootset 
            on _id=_ida order by bsample, _id, sqtr_n;
        quit; 

    %end;


        %macro runboot (rbun= );
            %put &rbun; 

            %syslput _all_ / remote=task&rbun;
            rsubmit task&rbun wait=no inheritlib = (work=shared);

            /* Add shared library to search formats created in parent code */
            options append=(fmtsearch=(shared));

    /**************************************************************************************/
    /* ESTIMATE INVERSE PROBABILITY OF TREATMENT WEIGHTS WITHIN EACH BOOTSTRAPPED SAMPLE
    /**************************************************************************************/

    proc sort data=shared.bootsample&RBUN; by bsample sqtr_n; run;

    /* estimate weights within bootstrapped sample */ 
        proc genmod data=shared.bootsample&RBUN desc; 
            by bsample /* sqtr_n */; 
            class iiswn PATID sqtr_n / param=ref; 
            model iiswn(event='1') = &WEIGHTVARS / dist=bin link=logit; 
            repeated subject=PATID / corr=exch; 
            freq numberhits; 
            output out=proba&RBUN (keep=PATID sqtr_n iiswn ps1 bsample) predicted=ps1; 
        run; 

    /* unconditional probability of insti switch */ 
        proc genmod data=shared.bootsample&RBUN desc; 
            by bsample /* sqtr_n */; 
            class iiswn PATID  sqtr_n  / param=ref; 
            model iiswn(event='1') =  sqtr_n / dist=bin link=logit; 
            repeated subject=PATID / corr=exch; 
            freq numberhits; 
            output out=probu&RBUN (keep=patid sqtr_n ps0 bsample) predicted=ps0; 
        run; 

    /*merge prediction estimates and calculate iptw */ 
        proc sql; 
            create table boot_iptw&RbUN (keep=PATID bsample sqtr_n boot_s_iptw) as 
            select a.PATID, 
                   a.bsample, 
                   a.sqtr_n, 
                   a.iiswn,
                   ((a.iiswn*u.ps0) + ((1-a.iiswn)*(1-u.ps0))) / ((a.iiswn*a.ps1) + (1-a.iiswn)*(1-a.ps1)) as boot_s_iptw
            from 
                proba&RbUN as a 
            left join 
                probu&RbUN (rename=(PATID=PATIDU sqtr_n=sqtr_nU bsample=bsampleU)) as u 
            on 
                a.PATID   = u.PATIDU  and 
                a.sqtr_n  = u.sqtr_nU and 
                a.bsample = u.bsampleU;
        quit; 


        /* merge weitht data back with follow-up data */ 
        proc sql;
            create table bootdat&RbUN (drop=PATID1 sqtr_n1 bsample1) as 
            select iptw.*, bootsample.*
            from 
                boot_iptw&RbUN (rename=(PATID=PATID1 sqtr_n=sqtr_n1 bsample=bsample1)) as iptw
            left join 
                shared.bootsample&RbUN as bootsample
            on 
                iptw.patid1   = bootsample.patid  and 
                iptw.sqtr_n1  = bootsample.sqtr_n and 
                iptw.bsample1 = bootsample.bsample
            order by bsample, PATID, sqtr_n; 
        quit;  

        /************************************************************************************/
        /* STEP THROUGH MAIN ANALYSIS WITHIN EACH BOOTSTRAPPED SAMPLE
        /************************************************************************************/      

        proc phreg data=bootdat&RbUN; 
            by bsample; 
            ods output ParameterEstimates=shared.p_ests_&rbun; 
            class iiswn (ref='0') / param=ref; 

            /* CONTROLLING FOR &CNTRLFOR */ 
            %if %length (&CNTRLFOR)>0 %then %do; 
                model &FUPTIME*CNSR(1 2) = iiswn &cntrlfor / ties=efron; 
            %end; 

            /* PRIMARY MODEL */ 
            %else %do; 
                model &FUPTIME*CNSR(1 2) = iiswn / ties=efron; 
            %end;; 

            strata sqtr_n; 
            weight boot_s_iptw; 
            freq numberhits; 
            id PATID; 

        run; 

        proc sql;
            title "Tables During RSUBMIT &RbUN";
            select * 
            from dictionary.tables
            where LIBNAME = "WORK" or LIBNAME ="SHARED";
        quit;


        endrsubmit;


    %mend runboot; 


    %runboot(rbun=1);
    %runboot(rbun=2);
    %runboot(rbun=3);
    %runboot(rbun=4);

    waitfor _all_ task1 task2 task3 task4 ;
    rget;

    signoff _all_ ;


    proc sql;
        title "Tables After All RSUBMIT";
        select * 
        from dictionary.tables
        where libname = "WORK";
    quit;

    ods listing select all; 

    data p_ests_boot; 
        set p_ests_1
            p_ests_2
            p_ests_3
            p_ests_4;
    run; 

    title "Print of p_ests_boot";
    proc print data=p_ests_boot heading=horizontal noobs label;
    run cancel;


    /* calculate 2.5th and 97.5th precentiles of the beta and RR estimates from bootstrap samples only (not using main analysis) */ 
    proc univariate data=p_ests_boot noprint; 
        %if %length (&cntrlfor)>0 %then class Parameter;;
        var Estimate; 
        output out=boot_CIs pctlpre=logHR_ pctlpts=2.5, 97.5; 
    run; 

    %if %length (&cntrlfor)>0 %then %do; 
        proc sort data=p_ests_main; by Parameter; run; 
        proc sort data=boot_CIs;    by Parameter; run; 
    %end;; 

    /* [EK 01/11/2024: BOTH DATASETS ONLY HAVE 1 ROW SO MERGE WITHOUT BY STATEMENT IS NOT AN INSSUE] */ 
    options mergenoby=nowarn; 
    data results.&outdat; 
        merge p_ests_main /* from main model above */ 
              boot_CIs; 

        %if %length (&cntrlfor)>0 %then by Parameter;;

        HR = exp(Estimate); 
        lb_HR=exp(logHR_2_5); 
        ub_HR=exp(logHR_97_5);

        nboot=&nboot;

    run; 
    options mergenoby=warn; 

    ODS LISTING SELECT ALL; 

    /* print final results */ 
    proc print data=results.&outdat noobs heading=horizontal; 
        var HR lb_HR ub_HR;
        title1 "&title";
        title2 "95% CONFIDENCE INTERVALS USING &NBOOT SAMPLES";
    run; 

    
%mend; 

/* set desired number of bootstrap samples to run */ 
%let nboot=500; 

/* OVERALL - PRIMARY MODEL */ 
%seqboot (INDAT      = derived.seqtrialdat_ob_60_v2, 
          WHEREVAR   =, 
          WHEREVAL   =, 
          WEIGHTVARS = sqtr_n natalsexn agegp5n racegpn gbdcatn alcogp1n cigcatn subscatn dietcatn phactcatn arvdurcatn nadircatn egfrcatn rxln ascvd rand_year sqtr_blbmi, 
          OUTCOME    = iobesityn, 
          FUPTIME    = sqtr_fuptime_interval_365, 
          PHIMG      = ph_ob_full, 
          CNTRLFOR   =, 
          CNTRLREF   =, 
          NBOOT      = &NBOOT, 
          OUTDAT     = ob_overall_60, 
          TITLE      = HR FOR OBESITY - OVERALL);



/* CENSORING AT 3 YEARS OF FOLLOW-UP */ 
%seqboot (INDAT      = derived.seqtrialdat_ob_60_v2_3yr, 
          OUTDAT     = ob_overall_60_3yrs, 
          WEIGHTVARS = sqtr_n natalsexn agegp5n racegpn gbdcatn alcogp1n cigcatn subscatn dietcatn phactcatn arvdurcatn nadircatn egfrcatn rxln ascvd rand_year sqtr_blbmi, 
          OUTCOME    = iobesityn, 
          FUPTIME    = sqtr_fuptime_interval_365, 
          PHIMG      = ph_ob_3, 
          WHEREVAR   =, 
          WHEREVAL   =, 
          CNTRLFOR   =, 
          CNTRLREF   =, 
          NBOOT      = &NBOOT, 
          TITLE      = HR FOR OBESITY - CENSORING AT 3 YRS);


/* LIMITED TO TRIALS WITH 5 YEARS OF FOLLOW-UP */ 
%seqboot (INDAT      = derived.seqtrialdat_ob_60_v2 (where=(sqtr_n<20)), 
          WHEREVAR   = , 
          WHEREVAL   = , 
          WEIGHTVARS = sqtr_n natalsexn agegp5n racegpn gbdcatn alcogp1n cigcatn subscatn dietcatn phactcatn arvdurcatn nadircatn egfrcatn rxln ascvd rand_year sqtr_blbmi, 
          OUTCOME    = iobesityn, 
          FUPTIME    = sqtr_fuptime_interval_365, 
          PHIMG      = ph_ob_5, 
          CNTRLFOR   =, 
          CNTRLREF   =, 
          NBOOT      = &NBOOT, 
          OUTDAT     = ob_overall_60_5yrs, 
          TITLE      = HR FOR OBESITY - LIMITED TO SEQ TRIALS WITH 5 YEARS OF FUP);



ENDSAS; 





