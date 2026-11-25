# Baselines and variants on the twelve uniformly heated targets

- Pr_t profile of the present DNS: profile on 1 <= y+ <= 90; held at its value at y+ = 1 below and at y+ = 90 above (fixed before scoring); sensitivity: held beyond y+ = 60; values 1: 1.046, 2: 1.035, 5: 1.003, 10: 0.986, 15: 0.991, 20: 1.002, 30: 1.040, 40: 1.070, 60: 1.037, 90: 0.911.
- Check, Pr_t = 0.85 through this code against rate_laws_and_prediction.json: largest difference in the Nusselt error 0.00e+00.
- Nusselt-number error over the twelve targets: two rate constants -2.9 to -0.2%; coefficient profiles -4.3 to +1.8%; constant Pr_t = 0.85 +3.8 to +6.0%; Pr_t profile of the present DNS -3.7 to -1.6% (held beyond y+ = 60: -7.6 to -3.5%).
- Closest of the four, case by case: {"two_constants": 7, "prt_constant": 0, "prt_profile": 2, "coefficient_profiles": 3}.
- Quadratic form (C = 0.6150) coupled in the scalar: peak <u theta> +0.7 to +11.7%, profile 5-100 0.191-0.296, Nusselt +2.8 to +21.5%.
- Two-constant closure, Nusselt-number error by rounding of its constants: unrounded: -2.9 to -0.2%; three_decimals: -2.9 to -0.2%; two_decimals_transport_half_up: -3.1 to -0.3%; two_decimals_transport_half_down: -3.1 to -0.3%; two_decimals_rate_constants_only: -3.1 to -0.3% (unrounded against rate_laws_and_prediction.json: 0.0e+00).
- 24 variants (SHEAR): Nusselt -6.5 to +5.0%, peak -4.4 to +2.2%.
