#!/bin/bash
# realSFS text2saf converts a text saf (like the output of realSFS print) into
# a binary safv4. It used to:
#  - drop the last value of each site with -isbanded 0, so print -> text2saf
#    -> print gave -inf in the last column
#  - not check the order of the first two positions of a chromosome
#  - write a chromosome twice in the index when it came again after another
#    chromosome, so the saf could not be read
#  - put the sites of a chromosome with only zero length bands into the next
#    chromosome
#  - segfault on lines with too few values, write past its buffer for too
#    long bands, and segfault when an option had no value or no input file
#    was given
#  - exit with 0 and leave half written files on errors
# Runs on the samples in bamlikes/ with -doSaf 1 (thetacat/ref.fa as -anc).
#
# ./testText2saf.sh angsd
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

RESDIR=text2saf/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS text2saf: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

if ! ${ANGSD} -bam bamlikes/bam.filelist -GL 1 -doSaf 1 -anc thetacat/ref.fa -out ${RESDIR}/s >> ${LOG} 2>&1; then
	problem "-doSaf exited with an error"
	exit 1
fi
#nChr 4, chromosome 1
${REALSFS} print ${RESDIR}/s.saf.idx 2>>${LOG} > ${RESDIR}/s.txt
#the same sites also on chromosome 2, and banded versions of both
awk 'BEGIN{OFS="\t"}{$1="2"; print}' ${RESDIR}/s.txt > ${RESDIR}/c2.txt
cat ${RESDIR}/s.txt ${RESDIR}/c2.txt > ${RESDIR}/two.txt
banded(){
	awk '{printf "%s\t%s\t0\t%d", $1, $2, NF-2; for(i=3;i<=NF;i++) printf "\t%s", $i; print ""}' $1
}
banded ${RESDIR}/s.txt > ${RESDIR}/s_banded.txt
banded ${RESDIR}/two.txt > ${RESDIR}/two_banded.txt
#an empty line between the chromosomes is skipped
awk -v n="$(wc -l < ${RESDIR}/s.txt | tr -d " ")" '{print} NR==n{print ""}' ${RESDIR}/two.txt > ${RESDIR}/two_emptyline.txt

#text2saf of IN must give a saf that prints as EXPECTED
roundtrip(){
	local name=$1 in=$2 isbanded=$3 expected=$4
	if ! ${REALSFS} text2saf ${in} -outnames ${RESDIR}/rt_${name} -nchr 4 -isbanded ${isbanded} >> ${LOG} 2>&1; then
		problem "text2saf of ${in} -isbanded ${isbanded} exited with an error"
		return
	fi
	${REALSFS} print ${RESDIR}/rt_${name}.saf.idx 2>>${LOG} > ${RESDIR}/rt_${name}.txt
	if ! cmp -s ${RESDIR}/rt_${name}.txt ${expected}; then
		problem "text2saf of ${in} -isbanded ${isbanded} doesn't print as ${expected}"
	fi
}
roundtrip unbanded ${RESDIR}/s.txt 0 ${RESDIR}/s.txt
roundtrip banded ${RESDIR}/s_banded.txt 1 ${RESDIR}/s.txt
roundtrip two ${RESDIR}/two.txt 0 ${RESDIR}/two.txt
roundtrip two_banded ${RESDIR}/two_banded.txt 1 ${RESDIR}/two.txt
roundtrip two_emptyline ${RESDIR}/two_emptyline.txt 0 ${RESDIR}/two.txt

#a chromosome with only a zero length band must stay its own chromosome
printf "A\t1\t0\t0\nB\t1\t0\t5\t0\t-1\t-2\t-3\t-4\n" > ${RESDIR}/zero.txt
if ! ${REALSFS} text2saf ${RESDIR}/zero.txt -outnames ${RESDIR}/zero -nchr 4 -isbanded 1 >> ${LOG} 2>&1; then
	problem "text2saf with a zero length band exited with an error"
else
	nchrs=$(${REALSFS} print_header ${RESDIR}/zero.saf.idx 2>&1 | awk -F'\t' '$4=="A"||$4=="B"' | wc -l)
	if [[ ${nchrs} -ne 2 ]]; then
		problem "text2saf with a zero length band on chromosome A didn't give chromosomes A and B"
	fi
fi

#these must exit with 1 and not leave output files
fails(){
	local what=$1 text=$2
	shift 2
	printf "${text}" > ${RESDIR}/bad.txt
	rm -f ${RESDIR}/bad.saf*
	${REALSFS} text2saf $@ >> ${LOG} 2>&1
	local e=$?
	if [[ ${e} -ne 1 ]]; then
		problem "text2saf with ${what} exited with ${e}, not 1"
	fi
	if ls ${RESDIR}/bad.saf* > /dev/null 2>&1; then
		problem "text2saf with ${what} left ${RESDIR}/bad.saf*"
	fi
}
OK="1\t5\t0\t3\t-1\t0\t-2\n"
ARGS="${RESDIR}/bad.txt -outnames ${RESDIR}/bad -nchr 2 -isbanded 1"
fails "the 2nd position before the 1st" "${OK}1\t3\t0\t3\t-1\t0\t-2\n" ${ARGS}
fails "the 3rd position before the 2nd" "${OK}1\t6\t0\t3\t-1\t0\t-2\n1\t2\t0\t3\t-1\t0\t-2\n" ${ARGS}
fails "the same position twice" "${OK}${OK}" ${ARGS}
fails "a chromosome that comes again" "${OK}2\t1\t0\t3\t-1\t0\t-2\n${OK}" ${ARGS}
fails "no band" "1\t5\n" ${ARGS}
fails "too few values" "1\t5\t0\t3\t-1\t0\n" ${ARGS}
fails "too many values" "1\t5\t0\t3\t-1\t0\t-2\t-3\n" ${ARGS}
fails "a band longer than nChr+1" "1\t5\t0\t4\t-1\t0\t-2\t-3\n" ${ARGS}
fails "a band starting after nChr" "1\t5\t3\t1\t-1\n" ${ARGS}
fails "position 0" "1\t0\t0\t3\t-1\t0\t-2\n" ${ARGS}
fails "-nchr 3 for 3 values with -isbanded 0" "1\t5\t-1\t0\t-2\n" ${RESDIR}/bad.txt -outnames ${RESDIR}/bad -nchr 3 -isbanded 0
fails "-nchr without a value" "${OK}" ${RESDIR}/bad.txt -outnames ${RESDIR}/bad -isbanded 1 -nchr
fails "no input file" "${OK}" -outnames ${RESDIR}/bad -nchr 2 -isbanded 1
fails "no -isbanded" "${OK}" ${RESDIR}/bad.txt -outnames ${RESDIR}/bad -nchr 2
fails "-isbanded 2" "${OK}" ${RESDIR}/bad.txt -outnames ${RESDIR}/bad -nchr 2 -isbanded 2
fails "a missing input file" "${OK}" ${RESDIR}/missing.txt -outnames ${RESDIR}/bad -nchr 2 -isbanded 1

exit ${RVAL}
