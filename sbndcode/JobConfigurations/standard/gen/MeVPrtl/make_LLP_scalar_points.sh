#!/bin/bash
#
# Writes the per-point job configurations of the LLP scalar benchmark
# (K+ -> pi+ S, S -> e+e-, simplified framework of arXiv:2304.11189):
#   prodMeVPrtl_LLP_scalar_<point>_TPC_sbnd.fcl                (signal only)
#   prodoverlay_corsika_MeVPrtl_LLP_scalar_<point>_TPC_sbnd.fcl (with CORSIKA cosmics)
#
# Usage: ./make_LLP_scalar_points.sh   (run it in this directory)
# To add a point, add a line "mass[MeV] ctau[cm]" to POINTS.

cd "$(dirname "$0")" || exit 1

BRPROD=1e-11
BRPROD_TAG=1em11
BREE=1.0
BREE_TAG=1p0

POINTS=(
  "100 1000"
  "100 5000"
  "100 10000"
  "250 1000"
  "250 5000"
  "250 10000"
)

write_point() {
  local base=$1 mass_gev=$2 ctau_cm=$3 out=$4
  cat > "$out" <<EOL
#include "${base}"

###----------Set scalar mass [GeV]----------###
scalarM: ${mass_gev}
physics.producers.generator.Flux.M: @local::scalarM
physics.producers.generator.RayTrace.ReferencePrtlMass: @local::scalarM
physics.producers.generator.Decay.ReferenceMass: @local::scalarM

###----------Set production BR(K -> pi S)----------###
BRprod: ${BRPROD}
physics.producers.generator.Flux.BRprod: @local::BRprod

###----------Set scalar lifetime c*tau [cm]----------###
CTau_cm: ${ctau_cm}
physics.producers.generator.Decay.CTau_cm: @local::CTau_cm
physics.producers.generator.Decay.ReferenceCTau_cm: @local::CTau_cm

###----------Set decay BR(S -> e+e-)----------###
BR_ee: ${BREE}
physics.producers.generator.Decay.BR_ee: @local::BR_ee

###-----------Verbose--------------###
#include "set_MeVPrtl_Verbose.fcl"

###----------Set geometry ----------###
#include "set_MeVPrtl_GeoTPC.fcl"
EOL
  echo "  $out"
}

echo "Written:"
for P in "${POINTS[@]}"; do
  set -- $P
  MASS_MEV=$1
  CTAU_CM=$2
  MASS_GEV=$(awk "BEGIN {printf \"%.3f\", ${MASS_MEV}/1000}")
  NAME="m${MASS_MEV}_BRprod${BRPROD_TAG}_ctau${CTAU_CM}_BRee${BREE_TAG}_TPC_sbnd"

  write_point prodMeVPrtl_LLP_scalar_sbnd.fcl                "$MASS_GEV" "$CTAU_CM" "prodMeVPrtl_LLP_scalar_${NAME}.fcl"
  write_point prodoverlay_corsika_MeVPrtl_LLP_scalar_sbnd.fcl "$MASS_GEV" "$CTAU_CM" "prodoverlay_corsika_MeVPrtl_LLP_scalar_${NAME}.fcl"
done
