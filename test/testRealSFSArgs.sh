#!/bin/bash
# The options and errors of realSFS (misc/realSFS_args.cpp, realSFS.cpp and
# realSFS_shared.cpp). It used to:
#  - segfault for an option without a value and for no saf files
#  - exit with 0 for wrong or missing options, for a region or -sites without
#    sites (with no output), and in saf2theta, fst index, print_header and bins
#  - take an unknown option as a saf file
#  - allocate memory for stop-start sites with -r, also when the chromosome has
#    far fewer sites
#  - call dirname twice on the saf name for print -oldout, which glibc changes,
#    so shared.pos.gz was written in the directory above the saf
#  - hang for a saf file with 0 sites (print, the sfs) or segfault (saf2theta, dadi)
# The saf files are made with text2saf.
#
# ./testRealSFSArgs.sh angsd
if [[ $# -lt 1 ]]
then
	echo "Must supply an angsd binary; will exit"
	exit 1
fi
ANGSD=${1}
REALSFS=$(dirname ${ANGSD})/misc/realSFS

LOG=${0}.log
rm -f ${LOG}

echo "==========${0}==========" >> ${LOG}
echo "Running test: ${0} with ${ANGSD}" >> ${LOG}

RESDIR=realsfsargs/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}/sub

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS options and errors: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

#two populations, nChr 4, 20 sites on chromosome 1
for p in 1 2; do
	seq 1 20 | awk -v p=${p} '{c=($1*p)%5; printf "1\t%s", $1; for(i=0;i<=4;i++) printf "\t%s", (i==c)?0:-5; print ""}' > ${RESDIR}/p${p}.txt
	if ! ${REALSFS} text2saf ${RESDIR}/p${p}.txt -outnames ${RESDIR}/sub/p${p} -nchr 4 -isbanded 0 >> ${LOG} 2>&1; then
		problem "text2saf exited with an error"
		exit 1
	fi
done
P1=${RESDIR}/sub/p1.saf.idx
P2=${RESDIR}/sub/p2.saf.idx
echo "1 1 1 1 1" > ${RESDIR}/flat.sfs
awk 'BEGIN{for(i=0;i<25;i++) printf "1 "; print ""}' > ${RESDIR}/flat2d.sfs
printf "9\t5\n" > ${RESDIR}/sites9.txt
${ANGSD} sites index ${RESDIR}/sites9.txt >> ${LOG} 2>&1

#these must work
works(){
	local what=$1
	shift
	if ! ${REALSFS} $@ > ${RESDIR}/out.txt 2>> ${LOG}; then
		problem "${what} exited with an error"
	fi
}
works "the sfs" ${P1} -m 1 -maxiter 2
works "the 2d sfs" ${P1} ${P2} -m 1 -maxiter 2
works "saf2theta" saf2theta ${P1} -sfs ${RESDIR}/flat.sfs -outname ${RESDIR}/theta
works "fst index" fst index ${P1} ${P2} -sfs ${RESDIR}/flat2d.sfs -fstout ${RESDIR}/fst

#-r with a stop far after the last site must not allocate for all of it
${REALSFS} ${P1} -r 1:1-300000000 -m 1 -maxiter 1 > /dev/null 2> ${RESDIR}/err.txt
cat ${RESDIR}/err.txt >> ${LOG}
mb=$(grep "will require atleast" ${RESDIR}/err.txt | sed 's/.*atleast: \([0-9.]*\) megabyte.*/\1/')
if [[ -z "${mb}" ]] || awk -v mb=${mb} 'BEGIN{exit !(mb>10)}'; then
	problem "-r 1:1-300000000 wants '${mb}' megabyte for 20 sites"
fi

#print -oldout writes the old files next to the saf
rm -f ${RESDIR}/shared.pos.gz ${RESDIR}/sub/shared.pos.gz
if ! ${REALSFS} print ${P1} -oldout 1 >> ${LOG} 2>&1; then
	problem "print -oldout exited with an error"
elif [[ ! -s ${RESDIR}/sub/shared.pos.gz || ! -s ${RESDIR}/sub/p1.saf ]]; then
	problem "print -oldout didn't write ${RESDIR}/sub/shared.pos.gz and ${RESDIR}/sub/p1.saf"
fi

#these must exit with 1 and say why
fails(){
	local what=$1 msg=$2
	shift 2
	${REALSFS} $@ > ${RESDIR}/out.txt 2> ${RESDIR}/err.txt
	local e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 1 ]]; then
		problem "${what} exited with ${e}, not 1"
	elif ! grep -q -- "${msg}" ${RESDIR}/err.txt; then
		problem "${what} doesn't say '${msg}'"
	fi
}
for opt in -P -maxiter -nsites -tole -seed -sfs -r -sites; do
	fails "${opt} without a value" "Option ${opt} needs a value" ${P1} ${opt}
done
fails "-fstout without a value" "Option -fstout needs a value" fst index ${P1} ${P2} -sfs ${RESDIR}/flat2d.sfs -fstout
fails "an unknown option" "Unknown option: '-maxiterr'" ${P1} -maxiterr 5
fails "no saf files" "Must supply at least one saf.idx file" -P 2
fails "print without saf files" "Must supply at least one saf.idx file" print -P 2
fails "dadi without saf files" "Must supply at least one saf.idx file" dadi -P 2
fails "-resample_chr without -bootstrap" "Cannot use -resample_chr" ${P1} -resample_chr 1
fails "-resample_chr with -r" "Cannot use -resample_chr" ${P1} -bootstrap 2 -resample_chr 1 -r 1
fails "-r with a chromosome not in the saf" "Problem finding chromosome: '9'" ${P1} -r 9
fails "-win without -step" "Both -win and -step must be supplied" fst stats2 ${RESDIR}/fst.fst.idx -win 100
fails "-r with a region without sites" "No sites to use" ${P1} -r 1:100-200
fails "-sites without sites in the saf" "No sites to use" ${P1} -sites ${RESDIR}/sites9.txt
fails "winsfs, which is removed" "use 'realSFS -em window'" winsfs ${P1}
fails "saf2theta without -outname" "Must supply -outname" saf2theta ${P1} -sfs ${RESDIR}/flat.sfs
fails "saf2theta with two saf files" "Must supply one, and only one saf.idx file" saf2theta ${P1} ${P2} -sfs ${RESDIR}/flat.sfs -outname ${RESDIR}/bad
fails "saf2theta without -sfs" "Must supply one, and only one -sfs" saf2theta ${P1} -outname ${RESDIR}/bad
fails "saf2theta with a region without sites" "No sites to use" saf2theta ${P1} -sfs ${RESDIR}/flat.sfs -outname ${RESDIR}/bad -r 1:100-200
fails "fst index without -fstout" "Must supply -fstout" fst index ${P1} ${P2} -sfs ${RESDIR}/flat2d.sfs
fails "fst index without -sfs" "2dsfs priors instead of:0" fst index ${P1} ${P2} -fstout ${RESDIR}/bad
fails "fst index with one saf" "at least 2 populations" fst index ${P1} -sfs ${RESDIR}/flat.sfs -fstout ${RESDIR}/bad
fails "print_header with two saf files" "only implemented for single SAF" print_header ${P1} ${P2}
fails "bins without saf files" "No saf.idx files" bins -fold 1

#a saf file with 0 sites (no chromosomes) must not hang or crash: no sites to use, or no output
: > ${RESDIR}/empty.txt
${REALSFS} text2saf ${RESDIR}/empty.txt -outnames ${RESDIR}/sub/empty -nchr 4 -isbanded 0 >> ${LOG} 2>&1
E=${RESDIR}/sub/empty.saf.idx
printf ">1\nACGT\n" > ${RESDIR}/ref.fa
#macOS has no timeout, use the alarm of perl there
if ! command -v timeout > /dev/null; then
	timeout(){ perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }
fi
empty(){
	local what=$1 want=$2
	shift 2
	timeout 60 ${REALSFS} $@ > ${RESDIR}/out.txt 2> ${RESDIR}/err.txt
	local e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne ${want} ]]; then
		problem "${what} of a saf with 0 sites exited with ${e}, not ${want} (124 is a hang)"
	elif [[ ${want} -eq 1 ]] && ! grep -q "No sites to use" ${RESDIR}/err.txt; then
		problem "${what} of a saf with 0 sites doesn't say 'No sites to use'"
	elif [[ -s ${RESDIR}/out.txt ]]; then
		problem "${what} of a saf with 0 sites writes output"
	fi
}
empty "the sfs" 1 ${E} -m 1
empty "window EM" 1 ${E} -em window
empty "the 2d sfs" 1 ${E} ${P1}
empty "the 2d sfs (second population)" 1 ${P1} ${E}
empty "saf2theta" 1 saf2theta ${E} -sfs ${RESDIR}/flat.sfs -outname ${RESDIR}/bad
empty "shuffle" 1 shuffle ${E} -outname ${RESDIR}/bad
empty "print" 0 print ${E}
empty "dadi" 0 dadi ${E} -sfs ${RESDIR}/flat.sfs -ref ${RESDIR}/ref.fa -anc ${RESDIR}/ref.fa

exit ${RVAL}
