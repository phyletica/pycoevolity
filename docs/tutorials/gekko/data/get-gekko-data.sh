#! /bin/bash

# Download the ipyrad loci files of three pairs of Gekko populations from the
# gekgo project (https://github.com/phyletica/gekgo), randomly subsample a
# small number of loci from each, and write each pair's loci as a NEXUS
# alignment with a charsets block (one charset per locus) for the tutorials.
# Only the 2 individuals of each population that have data for the most loci
# are kept (fewer gene copies make ecoevolity's analyses much faster).
#
# Usage: get-gekko-data.sh [NUMBER-OF-LOCI [SEED]]
#
# Requires loci2nex (from pycoevolity) and curl on PATH. The NEXUS files
# are written to the directory of this script; the downloaded loci files are
# kept in its 'loci' subdirectory, so rerunning (e.g., with a different
# number of loci) does not download them again.

set -e -o pipefail

number_of_loci="${1:-100}"
seed="${2:-1234}"

script_dir="$( cd -P "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"
loci_dir="${script_dir}/loci"

base_url="https://raw.githubusercontent.com/phyletica/gekgo/master/data/genomes/msg/ipyrad"

pair_names=(
    "G-crombota-rossi-BabuyanClaro-Calayan"
    "G-mindorensis-mindorensis-MaestreDeCampo-Masbate"
    "G-sp_a-sp_b-Dalupiri-CamiguinNorte"
)

# The individuals to remove from each pair (all but the 2 of each population
# with data for the most loci)
declare -A samples_to_remove
samples_to_remove["G-crombota-rossi-BabuyanClaro-Calayan"]="
    RMB_5953_Gekko_crombota_BabuyanClaro
    RMB_5968_Gekko_crombota_BabuyanClaro
    RMB_5970_Gekko_crombota_BabuyanClaro
    RMB_6052_Gekko_rossi_Calayan
    RMB_6058_Gekko_rossi_Calayan
    RMB_6060_Gekko_rossi_Calayan
"
samples_to_remove["G-mindorensis-mindorensis-MaestreDeCampo-Masbate"]="
    CDS_1461_Gekko_mindorensis_MaestreDeCampo
    CDS_757_Gekko_mindorensis_Masbate
"
samples_to_remove["G-sp_a-sp_b-Dalupiri-CamiguinNorte"]="
    RMB_5729_Gekko_sp.b_CamiguinNorte
    RMB_5730_Gekko_sp.b_CamiguinNorte
    RMB_5737_Gekko_sp.b_CamiguinNorte
    RMB_6369_Gekko_sp.a_Dalupiri
    RMB_6372_Gekko_sp.a_Dalupiri
    RMB_6373_Gekko_sp.a_Dalupiri
"

# Remove a partly written file if a step fails
part_path=""
clean_up() {
    if [ -n "$part_path" ]
    then
        rm -f "$part_path"
    fi
}
trap clean_up EXIT

mkdir -p "$loci_dir"

for pair_name in "${pair_names[@]}"
do
    loci_path="${loci_dir}/${pair_name}.loci.gz"
    if [ ! -e "$loci_path" ]
    then
        echo "Downloading loci of ${pair_name}..."
        part_path="${loci_path}.part"
        curl -fsSL -o "$part_path" \
            "${base_url}/${pair_name}_outfiles/${pair_name}.loci.gz"
        mv "$part_path" "$loci_path"
        part_path=""
    fi

    nex_path="${script_dir}/${pair_name}.nex"
    echo "Writing ${number_of_loci} random loci of ${pair_name} to $(basename "$nex_path")..."
    remove_args=()
    for sample in ${samples_to_remove["$pair_name"]}
    do
        remove_args+=(-d "$sample")
    done
    part_path="${nex_path}.part"
    loci2nex \
        "${remove_args[@]}" \
        --charsets \
        --subsample "$number_of_loci" \
        --seed "$seed" \
        "$loci_path" > "$part_path"
    mv "$part_path" "$nex_path"
    part_path=""
done
