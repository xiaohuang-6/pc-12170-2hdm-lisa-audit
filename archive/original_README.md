# PC-12170. Nonperturbative LISA forecasts for the two-Higgs-doublet transition

Constrain a second radial scalar to interpolate between zero and 0.6 with variable curvature. Compare four locking couplings and an effective barrier correction. The scalar path is a proxy for two doublet amplitudes, without gauge matching, angular dynamics or nonperturbative input.

Thin-wall approximation with Tc=1. Minimize surface tension among 41 constrained interpolation paths at degeneracy. Pressure difference equals the drawn latent energy times 1−T. Use S3/T=16πσ³/(3T Δp²), rate T⁴ exp(−S3/T), radiation expansion and four cumulative moments of the bubble radius for converted volume. Report rate and converted fraction at 50 linearly spaced cooling samples to T=0.4. Missing thresholds return −1. Reliability decreases at strong supercooling.

The four tasks each cover two control cases with 4096 realizations apiece. The indices a = case % 4 and b = case / 4 select parameters in the implementation. The generator seed is 1000003 × problem number + rep. These exploratory model tests use synthetic inputs. They do not establish observational agreement or replace the full open-problem requirements. Compare replicate means, uncertainty, sensitivity to controls and sample counts. A time guard can reduce the realized counts.

Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve. See run.sbatch for the production invocation. An extra final argument small exercises every control once at reduced cost.

