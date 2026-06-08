# SMStat
Testing methods for identifying mediators in high-dimensional mediation analysis

This package implements SMS methods for powerful high-dimensional mediation analysis. By exploiting symmetry, SMS calibrates the composite null distribution as a whole for FDR control. It also allows flexible combinations of the two p-values from the exposure--mediator and mediator--outcome association tests, including the maximum, and then enables construction of an omnibus test. Moreover, it permits direct use of effect-size estimates, bypassing the need to compute p-values. 

To install the package:

devtools::install_github("yijuanhu/SMStat")
