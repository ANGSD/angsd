#!/bin/bash
# misc/safreader.cpp reads the saf files for realSFS. It used to:
#  - segfault when given the .saf.gz or .saf.pos.gz instead of the .saf.idx,
#    because the magic value was checked after gzip decompression, where all
#    three files start with safv4
#  - crash (SIGBUS) for an index file name shorter than 3 characters
#  - read a band longer than nChr+1 into its buffer before checking it
#  - take a band of length 0 as the end of the data, so the values were put on
#    the wrong positions and the last site was lost
# It also wrote that new scaffolds will be silenced twice.
# safreader/input/badband.saf.* has one site with nChr 2 and a band of
# length 6, and safreader/input/zeroband.saf.* has sites 1-4 with a band of
# length 0 at site 2 (made with the text2saf from before it checked the bands).
# Runs on the samples in bamlikes/ with -doSaf 1 (thetacat/ref.fa as -anc).
#
# ./testSafReader.sh angsd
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

RESDIR=safreader/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with reading saf files: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

if ! ${ANGSD} -bam bamlikes/bam.filelist -GL 1 -doSaf 1 -anc thetacat/ref.fa -out ${RESDIR}/s >> ${LOG} 2>&1; then
	problem "-doSaf exited with an error"
	exit 1
fi

n=$(${REALSFS} print ${RESDIR}/s.saf.idx 2>>${LOG} | wc -l | tr -d ' ')
if [[ ${n} -ne 138 ]]; then
	problem "realSFS print of the saf gave ${n} sites, not 138"
fi

#these must exit with 1 and say why
fails(){
	local what=$1 msg=$2
	shift 2
	"$@" > /dev/null 2> ${RESDIR}/err.txt
	local e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 1 ]]; then
		problem "${what} exited with ${e}, not 1"
	elif ! grep -q "${msg}" ${RESDIR}/err.txt; then
		problem "${what} doesn't say '${msg}'"
	fi
}
cp ${RESDIR}/s.saf.idx ${RESDIR}/ab
echo "not a saf file" > ${RESDIR}/text.saf.idx
: > ${RESDIR}/empty.saf.idx
for prog in print sfs; do
	if [[ ${prog} == print ]]; then
		run(){ ${REALSFS} print $@; }
	else
		run(){ ${REALSFS} $@; }
	fi
	fails "${prog} with the .saf.gz" "not a saf index file" run ${RESDIR}/s.saf.gz
	fails "${prog} with the .saf.pos.gz" "not a saf index file" run ${RESDIR}/s.saf.pos.gz
	fails "${prog} with an index file named ab" "not a saf index file" run ${RESDIR}/ab
	fails "${prog} with a text file" "not a saf index file" run ${RESDIR}/text.saf.idx
	fails "${prog} with an empty index file" "not a saf index file" run ${RESDIR}/empty.saf.idx
	fails "${prog} with a band longer than nChr+1" "the saf file is broken" run safreader/input/badband.saf.idx
	fails "${prog} with a band of length 0" "the saf file is broken" run safreader/input/zeroband.saf.idx
done

#the message about silencing new scaffolds must come once
seq 1 1500 | awk '{printf "c%d\t1\t0\t-1\t-2\n", $1}' > ${RESDIR}/many.txt
if ! ${REALSFS} text2saf ${RESDIR}/many.txt -outnames ${RESDIR}/many -nchr 2 -isbanded 0 >> ${LOG} 2>&1; then
	problem "text2saf of 1500 chromosomes exited with an error"
else
	n=$(${REALSFS} ${RESDIR}/many.saf.idx -m 1 2>&1 > /dev/null | grep -c "will be silenced")
	if [[ ${n} -ne 1 ]]; then
		problem "realSFS of 1500 chromosomes wrote ${n} times that new scaffolds will be silenced, not once"
	fi
fi

exit ${RVAL}
