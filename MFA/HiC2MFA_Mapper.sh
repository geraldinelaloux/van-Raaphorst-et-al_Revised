#!/bin/bash
set -euo pipefail

function usage {
	echo ""
	echo "HiC2MFA_Mapper"
	echo ""
	echo "Uses the reads of a Hi-C experiment (hicstuff output) to create a"
	echo "depth-of-sequencing file to be analyzed as an MFA."
	echo ""
	echo "OUTPUT"
	echo "A txt file with the sequencing depth for each nucleotide of the reference genome"
	echo ""
	echo "USAGE"
	echo "  HiC2MFA_Mapper.sh -n [name of the experiment] -f [folder]"
	echo ""
	echo "  -n|--name     name of the experiment (the --prefix given to hicstuff), e.g. -n FO52"
	echo "                Used to locate <folder>/<name>/tmp/<name>.for.bam and <name>.rev.bam"
	echo "                and to name all generated files"
	echo "  -f|--folder   parent folder of the hicstuff output (e.g. hicstuff_out)"
}

TEMP=$(getopt -o n:f:h --long name:,folder:,help -- "$@")
eval set -- "$TEMP"

name=""
folder=""
while true ; do
	case "$1" in
		-h|--help)   usage ; exit 0 ;;
		-f|--folder) folder=$2 ; shift 2 ;;
		-n|--name)   name=$2 ; shift 2 ;;
		--) shift ; break ;;
		*) echo "Internal error!" ; exit 1 ;;
	esac
done

if [[ -z "$name" || -z "$folder" ]]; then
	usage ; exit 1
fi

outputFolder="${folder}/${name}"
outDir="${outputFolder}/HiC_2_MFA"
forBam="${outputFolder}/tmp/${name}.for.bam"
revBam="${outputFolder}/tmp/${name}.rev.bam"
log="${outDir}/${name}.HiC2MFA.log"

for f in "$forBam" "$revBam"; do
	if [[ ! -s "$f" ]]; then
		echo "ERROR: input file not found or empty: $f" ; exit 1
	fi
done

mkdir -p "$outDir"
: > "$log"

echo "[1/3] Merging for/rev BAM files..."
samtools merge -f -@ 4 "${outDir}/${name}_HiC2MFA_merge.bam" "$forBam" "$revBam" 2>> "$log"

echo "[2/3] Sorting by coordinate..."
samtools sort -@ 4 -o "${outDir}/${name}_HiC2MFA_merge_sorted.bam" "${outDir}/${name}_HiC2MFA_merge.bam" 2>> "$log"

echo "[3/3] Computing depth..."
samtools depth -d 1000000 "${outDir}/${name}_HiC2MFA_merge_sorted.bam" > "${outDir}/depth_${name}_HiC.txt" 2>> "$log"

echo "Done: ${outDir}/depth_${name}_HiC.txt"