# Analysis -> BEAST XML, data config and run settings, shared by 03_run_beast.sh and
# prepare_cluster_runs.sh (sourced, not executed).

EMPIRICAL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BEAST_DIR="$EMPIRICAL_DIR/beast"
MAIN_XML="IECoR_multitypespike_terrain.xml"
SEEDS=(101 102 103 104 105 106 107 108 109 110 111 112)
ANALYSIS_NAMES=(main sensitivity-buffer50km sensitivity-k3 sensitivity-noCalibrations sensitivity-nospikes
                sensitivity-controlPermutations sensitivity-shrinkagePrior
                sensitivity-controlPermutations-shrinkagePrior sampling-from-prior)

# Sets XML (file name in $BEAST_DIR), CFG (file name in $BEAST_DIR/configs) and DERIVE
# (empty, or a sed expression applied to the XML before running).
analysis_spec() {
  DERIVE=""
  case "$1" in
    main)                                           XML=$MAIN_XML;                                       CFG=config_25km_q90_k2.json ;;
    sensitivity-buffer50km)                         XML=$MAIN_XML;                                       CFG=config_50km_q90_k2.json ;;
    sensitivity-k3)                                 XML=IECoR_multitypespike_terrain_k3.xml;             CFG=config_25km_q90_k3.json ;;
    sensitivity-noCalibrations)                     XML=IECoR_multitypespike_terrain_noCalibrations.xml; CFG=config_25km_q90_k2_equalStartTypeProbs.json ;;
    sensitivity-nospikes)                           XML=$MAIN_XML;                                       CFG=config_25km_q90_k2.json
      DERIVE='s|<parameter id="useSpikeModel" spec="parameter.BooleanParameter" name="stateNode">1</parameter>|<parameter id="useSpikeModel" spec="parameter.BooleanParameter" name="stateNode">0</parameter>|' ;;
    sensitivity-controlPermutations)                XML=$MAIN_XML;                                       CFG=config_25km_q90_k2_controlpermuted.json ;;
    sensitivity-shrinkagePrior)                     XML=IECoR_multitypespike_terrain_spikeShrinkage.xml; CFG=config_25km_q90_k2.json ;;
    sensitivity-controlPermutations-shrinkagePrior) XML=IECoR_multitypespike_terrain_spikeShrinkage.xml; CFG=config_25km_q90_k2_controlpermuted.json ;;
    sampling-from-prior)                            XML=$MAIN_XML;                                       CFG=config_25km_q90_k2.json
      DERIVE='s|sampleFromPrior="false"|sampleFromPrior="true"|' ;;
    *) echo "Unknown analysis '${1:-}'. Known: ${ANALYSIS_NAMES[*]}" >&2; return 1 ;;
  esac
}

# Writes the XML to run for an analysis to <out file>; fails if a derivation changes nothing.
write_analysis_xml() {  # <analysis> <out file>
  analysis_spec "$1" || return 1
  if [ -z "$DERIVE" ]; then
    cp "$BEAST_DIR/$XML" "$2"
  else
    sed "$DERIVE" "$BEAST_DIR/$XML" > "$2"
    if cmp -s "$BEAST_DIR/$XML" "$2"; then
      echo "Derivation for $1 did not change $XML" >&2; return 1
    fi
  fi
}
