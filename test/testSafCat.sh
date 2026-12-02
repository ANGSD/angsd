#!/bin/bash
# realSFS cat merges saf files with different chromosomes. It used to:
#  - only compare the saf version from the 3rd file on, so a v3 and a v4 file
#    could be merged into a corrupt saf with exit 0
#  - stop with exit 0 and a half merged saf when nChr differed
#  - not check that the chromosomes differ, so the merged saf could not be read
#  - add the first name of a -b line once for every name on that line, and
#    hang on lines longer than 10000 characters
#  - crash when -outnames, -P or -b had no value
# realSFS check also exited with 0 for an unsorted saf.
# Runs on the samples in bamlikes/ with -doSaf 1 (thetacat/ref.fa as -anc).
# A copy of that saf with the chromosome renamed to 2 is made with text2saf.
#
# ./testSafCat.sh angsd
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

RESDIR=safcat/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS cat: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

head -1 bamlikes/bam.filelist > ${RESDIR}/one.filelist
#c1: chromosome 1, nChr 4; n2: chromosome 1, nChr 2
if ! ${ANGSD} -bam bamlikes/bam.filelist -GL 1 -doSaf 1 -anc thetacat/ref.fa -out ${RESDIR}/c1 >> ${LOG} 2>&1; then
	problem "-doSaf exited with an error"
	exit 1
fi
if ! ${ANGSD} -bam ${RESDIR}/one.filelist -GL 1 -doSaf 1 -anc thetacat/ref.fa -out ${RESDIR}/n2 >> ${LOG} 2>&1; then
	problem "-doSaf exited with an error"
	exit 1
fi
#c2: the sites of c1 on chromosome 2
${REALSFS} print ${RESDIR}/c1.saf.idx 2>>${LOG} > ${RESDIR}/c1.txt
awk 'BEGIN{OFS="\t"}{$1="2"; printf "%s\t%s\t0\t%d", $1, $2, NF-2; for(i=3;i<=NF;i++) printf "\t%s", $i; print ""}' ${RESDIR}/c1.txt > ${RESDIR}/c2banded.txt
if ! ${REALSFS} text2saf ${RESDIR}/c2banded.txt -outnames ${RESDIR}/c2 -nchr 4 -isbanded 1 >> ${LOG} 2>&1; then
	problem "text2saf exited with an error"
	exit 1
fi
${REALSFS} print ${RESDIR}/c2.saf.idx 2>>${LOG} > ${RESDIR}/c2.txt
cat ${RESDIR}/c1.txt ${RESDIR}/c2.txt > ${RESDIR}/expected.txt

#merging must give the sites of both files
merged(){
	local name=$1
	shift
	if ! ${REALSFS} cat $@ -outnames ${RESDIR}/${name} >> ${LOG} 2>&1; then
		problem "cat $* exited with an error"
		return
	fi
	${REALSFS} print ${RESDIR}/${name}.saf.idx 2>>${LOG} > ${RESDIR}/${name}.txt
	if ! cmp -s ${RESDIR}/${name}.txt ${RESDIR}/expected.txt; then
		problem "cat $* didn't give the sites of both files"
	fi
	if ! ${REALSFS} check ${RESDIR}/${name}.saf.idx >> ${LOG} 2>&1; then
		problem "check of the merged saf from cat $* exited with an error"
	fi
}
merged args ${RESDIR}/c1.saf.idx ${RESDIR}/c2.saf.idx
#two names on a line, a comment and a windows line end
printf "${RESDIR}/c1.saf.idx\t${RESDIR}/c2.saf.idx # ${RESDIR}/c1.saf.idx\r\n" > ${RESDIR}/two.list
merged two -b ${RESDIR}/two.list
#a line longer than 10000 characters
{ printf "${RESDIR}/c1.saf.idx"; printf '%12000s' ""; printf "${RESDIR}/c2.saf.idx\n"; } > ${RESDIR}/long.list
merged long -b ${RESDIR}/long.list

#these must exit with 1 and not write a merged saf
fails(){
	local what=$1
	shift
	rm -f ${RESDIR}/bad.saf*
	${REALSFS} cat $@ >> ${LOG} 2>&1
	local e=$?
	if [[ ${e} -ne 1 ]]; then
		problem "cat with ${what} exited with ${e}, not 1"
	fi
	if ls ${RESDIR}/bad.saf* > /dev/null 2>&1; then
		problem "cat with ${what} wrote ${RESDIR}/bad.saf*"
	fi
}
fails "the same chromosome twice" ${RESDIR}/c1.saf.idx ${RESDIR}/c1.saf.idx -outnames ${RESDIR}/bad
fails "a different nChr in the 2nd file" ${RESDIR}/c2.saf.idx ${RESDIR}/n2.saf.idx -outnames ${RESDIR}/bad
fails "no -outnames" ${RESDIR}/c1.saf.idx ${RESDIR}/c2.saf.idx
fails "-outnames without a value" ${RESDIR}/c1.saf.idx ${RESDIR}/c2.saf.idx -outnames
fails "-P without a value" ${RESDIR}/c1.saf.idx ${RESDIR}/c2.saf.idx -outnames ${RESDIR}/bad -P
fails "no saf files" -outnames ${RESDIR}/bad

#check must exit with 1 for an unsorted saf. The first two sites are swapped;
#text2saf doesn't check the order of the first two lines
awk 'NR==1{first=$0; next} NR==2{print; print first; next} {print}' ${RESDIR}/c2banded.txt > ${RESDIR}/unsorted.txt
${REALSFS} text2saf ${RESDIR}/unsorted.txt -outnames ${RESDIR}/unsorted -nchr 4 -isbanded 1 >> ${LOG} 2>&1
if [[ -f ${RESDIR}/unsorted.saf.idx ]]; then
	${REALSFS} check ${RESDIR}/unsorted.saf.idx >> ${LOG} 2>&1
	e=$?
	if [[ ${e} -ne 1 ]]; then
		problem "check of an unsorted saf exited with ${e}, not 1"
	fi
else
	echo "text2saf didn't make the unsorted saf, check of an unsorted saf not tested" >> ${LOG}
fi

exit ${RVAL}
