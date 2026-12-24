# RAYTHEIA
Three-dimensional high-performance dual-grid hybrid (MPI/OpenMP) reverse ray-tracing algorithm designed to solve direction-dependent equations. 

Click [here](http://itamos.readthedocs.io/) to visit the manual of the ITAMOS project and the RAYTHEIA algorithm.

## Example run

The default `params.dat` uses a synthetic lognormal fractal cloud in `ics/fractal_D24_128.dat`. It has a $128^3$ grid in a 10 pc box, mean hydrogen number density of 200 cm$^{-3}$, log-density standard deviation of 0.875, fractal dimension $D=2.4$ ($\beta=3.2$), and random seed 42. The SILCC-Zoom simulation data used in the [RAYTHEIA paper](https://doi.org/10.1093/mnras/stag906) are available on reasonable request to the corresponding author.

Install Git LFS, then run these commands from the repository root. The default build uses Intel MPI Fortran. For GNU MPI Fortran, use `make CMP=gcc`.

```sh
git lfs pull
make
mpirun -np 1 ./cd
```

The default `HAMMER=1` build writes the central-cell column densities to `sims/cdMaps.dat`. To compute effective visual extinction across the full grid, run `make clean` and rebuild with `make HAMMER=0`. This mode writes `Aveff.dat` in the run directory. For an MPI run, set the three process counts in `params.dat` and pass their product to `mpirun -np`.

## Citation

If you use RAYTHEIA in published research, please cite both the software and the algorithm paper.

- Software — [RAYTHEIA, Astrophysics Source Code Library, `ascl:2609.001`](https://ascl.net/2609.001).
- Algorithm paper — Zhu et al. (2026), *Monthly Notices of the Royal Astronomical Society*, 549(2), stag906. [DOI](https://doi.org/10.1093/mnras/stag906).

Machine-readable citation metadata are available in [CITATION.cff](CITATION.cff).

## License

RAYTHEIA's own code and the synthetic fractal-cloud dataset `ics/fractal_D24_128.dat` are licensed under the GNU General Public License, version 3 or any later version (`GPL-3.0-or-later`). See [LICENSE](LICENSE) for the full GPLv3 text.

The repository includes Fortran code from [HEALPix 2.12a](https://sourceforge.net/projects/healpix/files/Healpix_2.12a/) in `src/bit_manipulation.f90`, `src/healpix_types.f90`, and `src/m_Healpix.f90`. The HEALPix code is available under the GNU General Public License, version 2 or any later version (`GPL-2.0-or-later`). Those files retain the upstream copyright and license notices.
