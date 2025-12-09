# run_key: passiv_85_70_30
# model: passive
# alpha_i: 0.85              # Volumenfraktion intra  
# Ajx_percent: 70                   # 70% area disc perp in x
# Ajy_percent: 30                   # 30% area disc perp in y
# chi_cm_inv: 2975           # 1/cm
# domain_cm: [0.30, 0.03, 0] # (Lx, Ly, Lz)
# grid: [25, 25, 1]          # Nx, Ny, Nz (Anzahl Zellen)
# refines: 0
# grid: "25x25"
# dx_cm: 0.012
# dy_cm: 0.0012
# stimulus:
#   x_cm: [0.00, 0.075]
#   y_cm: [0.00, 0.0075]
#   t_ms: [0.00, 2.00]
#   amplitude: "-25",
# Iscale: 4.0
# Mi_mS_per_cm: {x: 2.017, y: 0.2, z: 0.0}
# Me_mS_per_cm: {x: 3.0, y: 3.0, z: 0.0}
# V_mV_min_max: [-80, 26]
# Ue_mV_min_max: [-0.98, 1.0]
# field_names: {V: V, Ue: Ue}
# notes: "passiver Lauf, anisotropes Mi, isotropes Me"
