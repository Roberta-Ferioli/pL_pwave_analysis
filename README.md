# pL_pwave_analysis
repo for analysis of p_wave for usmani potential with proton Lambda correlation function

Important information:

I always ran the code Usmani_systematic_random with 8 radii variations and 10 lambda variations, making 80 variations. I ran the code 24 times with different seeds, so it is 1920 variations for the 0-180 fit range. Then I made a chi2 vs. epsilon map with every single variation, so 1920 points in this map in total - for every of 51 epsilon bins (epsilon from 0.0 to 0.5) I did a mean of the chi2 values. The lowest mean of the chi2 is at eps = 0.25, and one sigma uncertainty (chi2+1) is +0.07 -0.05.

final epsilon: eps = 0.25 +0.07 -0.05 (stat) +0.03 -0.01 (syst)

where stat is: data uncertainty (sqrt(stat^2+syst^2)); radii variation (gaussian); lambda variations (uniform, ratio pS0/gen from 0,310 to 0,357), baseline pol0.

where syst is: comparison with the best epsilon obtained with fit range 0-160 (1920 variations, best_eps=0.28) and fit range 0-200 (1920 variations, best_eps=0.24)

lambda parameters (table 1) and radii(figure A.1 p-Lambda core https://www.hepdata.net/record/ins1791631 only stat uncrtainties) are from https://arxiv.org/pdf/2004.08018  (the current result is with a mistake, for mT 2 I put uncertainty 0.020517 instead of 0.050217)

