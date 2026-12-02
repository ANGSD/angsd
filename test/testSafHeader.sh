#!/bin/bash
# misc/header.cpp: -r parsing (get_region) and the bgzf read/seek/write helpers
# used by realSFS. These used to:
#  - segfault for -r without a value and for -r chr:-
#  - exit with 0 for -r chr:20-10 (and print start and stop swapped)
#  - exit with 0 when a saf file was truncated ("Problem reading chunk")
# Runs on the samples in bamlikes/ with -doSaf 1 (thetacat/ref.fa as -anc).
#
# ./testSafHeader.sh angsd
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

RESDIR=safheader/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS -r or reading saf files: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

if ! ${ANGSD} -bam bamlikes/bam.filelist -GL 1 -doSaf 1 -anc thetacat/ref.fa -out ${RESDIR}/s >> ${LOG} 2>&1; then
	problem "-doSaf exited with an error"
	exit 1
fi
SAF=${RESDIR}/s.saf.idx

#number of sites printed for a region, the saf has sites 2-139 on chromosome 1
nsites(){
	${REALSFS} print ${SAF} -r $1 2>>${LOG} | wc -l | tr -d ' '
}
for r in "1:10-20 11" "1:10-10 1" "1:130- 10" "1:-5 4" "1:4 1" "1 138"; do
	set -- ${r}
	n=$(nsites $1)
	if [[ ${n} -ne $2 ]]; then
		problem "realSFS print -r $1 gave ${n} sites, not $2"
	fi
done

#these must exit with 1
fails(){
	local what=$1
	shift
	"$@" > /dev/null 2>>${LOG}
	local e=$?
	if [[ ${e} -ne 1 ]]; then
		problem "${what} exited with ${e}, not 1"
	fi
}
fails "-r without a value" ${REALSFS} ${SAF} -r
fails "print -r without a value" ${REALSFS} print ${SAF} -r
fails "-r 1:-" ${REALSFS} print ${SAF} -r 1:-
fails "-r 1:20-10" ${REALSFS} print ${SAF} -r 1:20-10

#a truncated .saf.pos.gz and .saf.gz
for f in saf.pos.gz saf.gz; do
	mkdir -p ${RESDIR}/trunc_${f}
	cp ${RESDIR}/s.saf.idx ${RESDIR}/s.saf.pos.gz ${RESDIR}/s.saf.gz ${RESDIR}/trunc_${f}/
	head -c 60 ${RESDIR}/s.${f} > ${RESDIR}/trunc_${f}/s.${f}
	fails "print with a truncated .${f}" ${REALSFS} print ${RESDIR}/trunc_${f}/s.saf.idx
done

exit ${RVAL}
