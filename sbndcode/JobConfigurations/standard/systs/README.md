# DENT detector variation

DENT variation: data-driven cathode (cathode filter), data-driven distorted
E-field / displacement map (`SBND_DataMap_v4.root`) and measured drift
velocity (0.15532 cm/us).

## Workflow

1. CV:

   ```
   prodgenie_corsika_proton_rockbox0p1_sbnd.fcl
   standard_g4_rockbox_sbnd.fcl
   standard_detsim_sbnd.fcl
   standard_reco1_sbnd.fcl
   standard_reco2_sbnd.fcl
   cafmakerjob_sbnd_sce_systtools_and_fluxwgt_and_g4rw.fcl
   ```

2. DENT, starting from the gen-stage output of step 1:

   ```
   standard_g4_rockbox_sbnd_cathodefilt.fcl
   standard_detsim_sbnd_cathodefilt.fcl
   standard_reco1_sbnd.fcl
   standard_reco2_sbnd.fcl
   cafmakerjob_sbnd_sce_systtools_and_fluxwgt_and_g4rw.fcl
   ```

DENT is run separately from the gen-stage output, even though the
SimEnergyDeposits are saved, because the WireCell simulation is
non-deterministic. The DENT variation therefore includes the WireCell
randomness, to avoid a statistics shortage.

3. DENT, starting from the reco1 output of step 1:

   ```
   scrub_reco1_for_cathodefilt.fcl
   standard_g4_sbnd_cathodefilt_from_reco1.fcl
   standard_detsim_sbnd_cathodefilt_from_reco1.fcl
   standard_reco1_sbnd_cathodefilt_from_reco1.fcl
   standard_reco2_sbnd_cathodefilt_from_reco1.fcl
   cafmakerjob_sbnd_sce_systtools_and_fluxwgt_and_g4rw.fcl
   ```

   The stock DENT g4 stage cannot run on a reco1 file, because
   `detsim_drops` removes the `largeant` TPC-active SimEnergyDeposits it
   reads. These fcls instead apply the cathode filter to
   `ionandscint:priorSCE`, which holds the same deposits (un-shifted
   positions). The input reco1 file must have been made with a
   `detsim_drops` that keeps `ionandscint:priorSCE`. WireCell is re-run, so
   this chain also includes the WireCell randomness.

   Every stage after the scrub uses a new process name (`G4DENT`,
   `DetSimDENT`, `Reco1DENT`, `Reco2DENT`), because art does not allow a
   process name that is already in the file's history. The existing scrubs
   (`scrub_PDS_detsim_reco1.fcl`, `scrub_g4_wcls_detsim_reco1.fcl`) are not
   suitable for DENT.
