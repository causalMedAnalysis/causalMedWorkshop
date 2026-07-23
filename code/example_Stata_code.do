capture clear all 
capture log close 

/*** SETUP ***/

*install cmed package
net install cmed, ///
from("https://raw.github.com/causalMedAnalysis/cmed/master/") replace

*load data
global datadir "https://github.com/causalMedAnalysis/causalMedWorkshop/raw/refs/heads/main/data/" 
use "${datadir}immigration.dta", clear

*specify variables
global C ppage female hs sc ba ppincimp
global D tone_eth
global M p_harm
global Y immigr

/*** NATURAL EFFECTS THROUGH A SINGLE MEDIATOR ***/

*linear modeling
cmed linear $Y $M $D = $C, nointer reps(1000) seed(1234) 

*simulation
cmed simulate ((ologit) $Y) ((ologit) $M) $D = $C, ///
nsim(10) reps(100) seed(1234)

*weighting
cmed ipw $Y $M $D = $C, reps(1000) seed(1234) censor(1 99)

*regression imputation
cmed impute ((regress) $Y) $M $D = $C, cxd reps(1000) seed(1234)

*mr estimation
cmed mr $Y $M $D = $C, reps(1000) seed(1234) censor(1 99)

*dml estimation
cmed dml $Y $M $D = $C, method(lasso) censor(1 99) seed(1234)

/*** MULTIVARIATE NATURAL EFFECTS ***/

*specify mediators
global M1 p_harm
global M2 emo

*linear modeling
cmed linear $Y ($M2 $M1) $D = $C, nointer reps(1000) seed(1234) 

*simulation
cmed simulate ((ologit) $Y) ((ologit) $M2 (ologit) $M1) $D = $C, ///
nsim(10) reps(100) seed(1234)

*weighting
cmed ipw $Y ($M2 $M1) $D = $C, reps(1000) seed(1234) censor(1 99)

*regression imputation
cmed impute ((regress) $Y) ($M2 $M1) $D = $C, cxd reps(1000) seed(1234)

*mr estimation
cmed mr $Y ($M2 $M1) $D = $C, reps(1000) seed(1234) censor(1 99)

*dml estimation
cmed dml $Y ($M2 $M1) $D = $C, method(lasso) censor(1 99) seed(1234)

/*** PATH-SPECIFIC EFFECTS ***/

*linear modeling
cmed linear $Y ($M2 $M1) $D = $C, nointer reps(1000) seed(1234) paths 

*simulation
cmed simulate ((ologit) $Y) ((ologit) $M2 (ologit) $M1) $D = $C, ///
nsim(10) reps(100) seed(1234) paths

*weighting
cmed ipw $Y ($M2 $M1) $D = $C, reps(1000) seed(1234) censor(1 99) paths

*regression imputation
cmed impute ((regress) $Y) ($M2 $M1) $D = $C, cxd reps(1000) seed(1234) paths

*mr estimation
cmed mr $Y ($M2 $M1) $D = $C, reps(1000) seed(1234) censor(1 99) paths

*dml estimation
cmed dml $Y ($M2 $M1) $D = $C, method(lasso) censor(1 99) seed(1234) paths
