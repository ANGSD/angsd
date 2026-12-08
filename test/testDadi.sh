#!/bin/bash
# realSFS dadi prints the most likely number of derived alleles in each
# population for the variable sites, with the bases around them from -ref and
# -anc. It used to:
#  - read before the fasta sequence for a site at position 1 and print the
#    NUL at the end of it for a site at the last position
#  - print the sites with all derived alleles in all populations, but not the
#    sites with no derived alleles
#  - exit with 0 without -sfs, for a -ref/-anc file that could not be opened or
#    a chromosome not in it, and for positions after the end of the fasta
# The saf files are made with text2saf, nChr 4, and thetacat/ref.fa is used as
# -ref and -anc (chromosome 1 is 150 bp).
#
# ./testDadi.sh angsd
if [[ $# -lt 1 ]]
then
	echo "Must supply an angsd binary; will exit"
	exit 1
fi
ANGSD=${1}
REALSFS=$(dirname ${ANGSD})/misc/realSFS
FA=thetacat/ref.fa

LOG=${0}.log
rm -f ${LOG}

echo "==========${0}==========" >> ${LOG}
echo "Running test: ${0} with ${ANGSD}" >> ${LOG}

RESDIR=dadi/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS dadi: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

#makes NAME.saf.* from lines "chr pos count", where count is the most likely
#number of derived alleles (log likelihood 0, the others -5)
mksaf(){
	local name=$1
	shift
	printf "$*" | awk 'BEGIN{OFS="\t"}{printf "%s\t%s", $1, $2; for(i=0;i<=4;i++) printf "\t%s", (i==$3)?0:-5; print ""}' > ${RESDIR}/${name}.txt
	if ! ${REALSFS} text2saf ${RESDIR}/${name}.txt -outnames ${RESDIR}/${name} -nchr 4 -isbanded 0 >> ${LOG} 2>&1; then
		problem "text2saf of ${name} exited with an error"
		exit 1
	fi
}
echo "1 1 1 1 1" > ${RESDIR}/flat.sfs
#the first and last base of chromosome 1, two sites that are not variable, a
#fixed difference between the populations and the first base of chromosome 2
mksaf a "1 1 2\n1 75 4\n1 76 0\n1 77 4\n1 150 1\n2 1 2\n"
mksaf b "1 1 2\n1 75 4\n1 76 0\n1 77 0\n1 150 0\n2 1 2\n"
P=0.973756
printf "NCA\tNCA\t1\t1\t2\t${P}\t2\t${P}\n" > ${RESDIR}/expected.txt
printf "CTG\tCTG\t1\t77\t4\t${P}\t0\t${P}\n" >> ${RESDIR}/expected.txt
printf "TCN\tTCN\t1\t150\t1\t${P}\t0\t${P}\n" >> ${RESDIR}/expected.txt
printf "NTC\tNTC\t2\t1\t2\t${P}\t2\t${P}\n" >> ${RESDIR}/expected.txt

if ! ${REALSFS} dadi ${RESDIR}/a.saf.idx ${RESDIR}/b.saf.idx -sfs ${RESDIR}/flat.sfs -sfs ${RESDIR}/flat.sfs -ref ${FA} -anc ${FA} > ${RESDIR}/out.txt 2>> ${LOG}; then
	problem "dadi exited with an error"
elif ! cmp -s ${RESDIR}/out.txt ${RESDIR}/expected.txt; then
	problem "dadi didn't give ${RESDIR}/expected.txt"
	diff ${RESDIR}/out.txt ${RESDIR}/expected.txt | cat -v
fi

#these must exit with 1 and say why
mksaf far "1 200 2\n"
mksaf nochr "5 3 2\n"
fails(){
	local what=$1 msg=$2
	shift 2
	${REALSFS} dadi $@ > /dev/null 2> ${RESDIR}/err.txt
	local e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 1 ]]; then
		problem "dadi with ${what} exited with ${e}, not 1"
	elif ! grep -q -- "${msg}" ${RESDIR}/err.txt; then
		problem "dadi with ${what} doesn't say '${msg}'"
	fi
}
fails "no -sfs" "Must supply a perpopulation prior" ${RESDIR}/a.saf.idx
fails "one -sfs for two populations" "Must supply a perpopulation prior" ${RESDIR}/a.saf.idx ${RESDIR}/b.saf.idx -sfs ${RESDIR}/flat.sfs
fails "a missing -ref file" "Problem opening -ref fasta" ${RESDIR}/a.saf.idx -sfs ${RESDIR}/flat.sfs -ref ${RESDIR}/missing.fa
fails "a missing -anc file" "Problem opening -anc fasta" ${RESDIR}/a.saf.idx -sfs ${RESDIR}/flat.sfs -anc ${RESDIR}/missing.fa
fails "a position after the end of -ref" "after the end of the -ref fasta" ${RESDIR}/far.saf.idx -sfs ${RESDIR}/flat.sfs -ref ${FA}
fails "a position after the end of -anc" "after the end of the -anc fasta" ${RESDIR}/far.saf.idx -sfs ${RESDIR}/flat.sfs -anc ${FA}
fails "a chromosome not in -ref" "Problem reading chromosome 5 from the -ref fasta" ${RESDIR}/nochr.saf.idx -sfs ${RESDIR}/flat.sfs -ref ${FA}

exit ${RVAL}
