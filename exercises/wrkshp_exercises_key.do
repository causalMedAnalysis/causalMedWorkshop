capture clear all 
capture log close 

/*** SETUP ***/

*install cmed package
net install cmed, ///
from("https://raw.github.com/causalMedAnalysis/cmed/master/") replace

*load data
global datadir "https://github.com/causalMedAnalysis/causalMedWorkshop/raw/refs/heads/main/data/" 
use "${datadir}nlsy.dta", clear

*specify variables
global C female black hispan famsize afqt3 paredu parinc_prank
global D att22
global M ever_unemp_age3539
global Y std_cesd_age40

/*** QUESTION 1 ***/
cmed linear $Y $M $D = $C, cxd reps(200) seed(1234)

/*** QUESTION 2 ***/
cmed ipw $Y $M $D = $C, censor(1 99) reps(200) seed(1234) 

/*** QUESTION 3 ***/
cmed impute ((regress) $Y) $M $D = $C, cxd reps(200) seed(1234)  
/***QUESTION 4 ***/
cmed dml $Y $M $D = $C, method(lasso) censor(1 99) seed(1234)

/*** QUESTION 5 ***/
global M1 ever_unemp_age3539
global M2 log_faminc_adj_age3539

cmed impute ((regress) $Y) ($M2 $M1) $D = $C, cxd reps(200) seed(1234)
cmed dml $Y ($M2 $M1) $D = $C, method(lasso) censor(1 99) seed(1234)

/*** QUESTION 6 ***/
cmed impute ((regress) $Y) ($M2 $M1) $D = $C, cxd reps(200) seed(1234) paths
cmed dml $Y ($M2 $M1) $D = $C, method(lasso) censor(1 99) seed(1234) paths

/*** QUESTION 7 ***/
* There is considerable evidence that income mediates the effects of college attendance on depression, but not unemployment.

* The main threat to the credibility of these inferences is unobserved confounding of the treatment-outcome, treatment-mediator, and mediator-outcome relationships