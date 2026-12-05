#!/bin/bash
# misc/fstreader.cpp reads the fst index for realSFS fst print/stats/stats2.
# It used to:
#  - segfault when given the .fst.gz instead of the .fst.idx, because the magic
#    value was checked after gzip decompression, where both start with fstv1
#  - read past its buffer for a text file or a file shorter than 8 bytes
#  - crash (SIGBUS) for an index file name shorter than 3 characters
#  - exit with 0 for a missing .fst.idx or .fst.gz, a saf index, no file and
#    an unknown fst option
# The saf files are made with text2saf.
#
# ./testFstReader.sh angsd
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

RESDIR=fstreader/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with reading fst files: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

#two populations, nChr 2, 10 sites
for p in 1 2; do
	seq 1 10 | awk -v p=${p} '{c=($1*p)%3; printf "1\t%s", $1; for(i=0;i<=2;i++) printf "\t%s", (i==c)?0:-1000; print ""}' > ${RESDIR}/p${p}.txt
	if ! ${REALSFS} text2saf ${RESDIR}/p${p}.txt -outnames ${RESDIR}/p${p} -nchr 2 -isbanded 0 >> ${LOG} 2>&1; then
		problem "text2saf exited with an error"
		exit 1
	fi
done
echo "1 1 1 1 1 1 1 1 1" > ${RESDIR}/flat.sfs
if ! ${REALSFS} fst index ${RESDIR}/p1.saf.idx ${RESDIR}/p2.saf.idx -sfs ${RESDIR}/flat.sfs -fstout ${RESDIR}/p >> ${LOG} 2>&1; then
	problem "fst index exited with an error"
	exit 1
fi
n=$(${REALSFS} fst print ${RESDIR}/p.fst.idx 2>> ${LOG} | wc -l | tr -d ' ')
if [[ ${n} -ne 10 ]]; then
	problem "fst print gave ${n} sites, not 10"
fi

#these must exit with 1 and say why
fails(){
	local what=$1 msg=$2
	shift 2
	${REALSFS} fst $@ > /dev/null 2> ${RESDIR}/err.txt
	local e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 1 ]]; then
		problem "fst ${what} exited with ${e}, not 1"
	elif ! grep -q -- "${msg}" ${RESDIR}/err.txt; then
		problem "fst ${what} doesn't say '${msg}'"
	fi
}
cp ${RESDIR}/p.fst.idx ${RESDIR}/ab
echo "not an fst file" > ${RESDIR}/text.fst.idx
: > ${RESDIR}/empty.fst.idx
head -c 30 ${RESDIR}/p.fst.idx > ${RESDIR}/trunc.fst.idx
cp ${RESDIR}/p.fst.gz ${RESDIR}/trunc.fst.gz
cp ${RESDIR}/p.fst.idx ${RESDIR}/nogz.fst.idx
for prog in print stats; do
	fails "${prog} with the .fst.gz" "not an fst index file" ${prog} ${RESDIR}/p.fst.gz
	fails "${prog} with an index file named ab" "not an fst index file" ${prog} ${RESDIR}/ab
	fails "${prog} with a text file" "not an fst index file" ${prog} ${RESDIR}/text.fst.idx
	fails "${prog} with an empty index file" "not an fst index file" ${prog} ${RESDIR}/empty.fst.idx
	fails "${prog} with a saf index" "not an fst index file" ${prog} ${RESDIR}/p1.saf.idx
	fails "${prog} with a truncated index file" "the fst index file is broken" ${prog} ${RESDIR}/trunc.fst.idx
	fails "${prog} with a missing index file" "Problem opening file" ${prog} ${RESDIR}/missing.fst.idx
	fails "${prog} without the .fst.gz" "Problem opening file" ${prog} ${RESDIR}/nogz.fst.idx
	fails "${prog} without a file" "Must supply an fst index file" ${prog}
done
fails "with an unknown option" "Unknown option" prnt ${RESDIR}/p.fst.idx

exit ${RVAL}
