# Run metadata for the full factorial data set

| Setting | Value |
|---|---:|
| Sweep identifier | `SWEEP-20261221T224103Z` |
| Material | Conventional tungsten baseline (`W`) |
| Heat-flux levels | 2.0 and 4.7 MW/m² |
| Thickness levels | 2, 3, and 4 mm |
| Cooling h multipliers | 40%, 60%, and 80% |
| Full factorial cells | 18 |
| Replicates per cell | 1 |
| Random seed | 20261213 |
| Transient / disruption events | 0 / 0 |
| Heating interval | 400 s |
| Cooldown interval | 400 s |
| Total wall integration | 800 s |
| Wall mesh | 52 graded finite-volume cells |
| Base time steps per phase | 20,000 (0.02 s per base step) |
| Coolant temperature | 70 °C |
| Nominal backside heat-transfer coefficient | 25,000 W/(m² K) |
| Effective backside coefficient | 10,000 / 15,000 / 20,000 W/(m² K) for 40 / 60 / 80% |
| Local patch area for energy accounting | 1.0 m² |

The plasma diagnostic uses its own short 5 ms particle-model window. It is not the 800 s wall integration and its unweighted particle hits are not used to normalize the prescribed wall heat flux.

The `cooling_h_multiplier_percent` field scales the nominal backside heat-transfer coefficient. It does not specify the fraction of total incoming wall energy removed.
