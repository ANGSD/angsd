#!/bin/bash
# realSFS fst print, stats and stats2 read an fst index. They used to:
#  - read past the positions when -r started after the last site, or when the
#    first window of stats2 started after it (e.g. a short chromosome)
#  - hang in stats2 without -win/-step
#  - give no Fst column in the stats2 header for 2 populations
#  - give one site too many in the Nsites column of stats2
#  - shift the windows of stats2 -type 1 -r one base to the left
#  - drop the last window of stats2 when it ended at the end of -r or the data
#  - exit with 0 for a chromosome that is not in the index
#  - overflow an int in the Reynolds fst for more than 645 chromosomes
# The saf files are made with text2saf. Each site has a likelihood of 0 for
# one number of derived alleles and -1000 for the others, so with a flat prior
# the posterior is 1 for that number.
#
# ./testFstStats.sh angsd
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

RESDIR=fststats/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS fst stats: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

#NAME NCHR AWKEXPR: a saf with the sites from stdin ("chr pos"), where AWKEXPR
#gives the number of derived alleles from the position p
mksaf(){
	local name=$1 nchr=$2 expr=$3
	awk -v n=${nchr} '{p=$2; c='"${expr}"'; printf "%s\t%s", $1, $2; for(i=0;i<=n;i++) printf "\t%s", (i==c)?0:-1000; print ""}' > ${RESDIR}/${name}.txt
	if ! ${REALSFS} text2saf ${RESDIR}/${name}.txt -outnames ${RESDIR}/${name} -nchr ${nchr} -isbanded 0 >> ${LOG} 2>&1; then
		problem "text2saf of ${name} exited with an error"
		exit 1
	fi
}
#NAME NCHR1 NCHR2: the fst index of NAME1 and NAME2 with a flat 2d prior
mkfst(){
	local name=$1 n1=$2 n2=$3
	awk -v n=$(( (n1+1)*(n2+1) )) 'BEGIN{for(i=0;i<n;i++) printf "1 "; print ""}' > ${RESDIR}/${name}.sfs
	if ! ${REALSFS} fst index ${RESDIR}/${name}1.saf.idx ${RESDIR}/${name}2.saf.idx -sfs ${RESDIR}/${name}.sfs -fstout ${RESDIR}/${name} >> ${LOG} 2>&1; then
		problem "fst index of ${name} exited with an error"
		exit 1
	fi
}

#1000 sites on chromosome 1 and 10 on chromosome 2, nChr 4
{ seq 1 1000 | awk '{print "1", $1}'; seq 1 10 | awk '{print "2", $1}'; } > ${RESDIR}/sites.txt
mksaf p1 4 "p%5" < ${RESDIR}/sites.txt
mksaf p2 4 "(p*3)%5" < ${RESDIR}/sites.txt
mkfst p 4 4
F=${RESDIR}/p.fst.idx

#the windows of stats2 as "chr firstpos lastpos Nsites", and the header
windows(){
	${REALSFS} fst stats2 ${F} -win 100 -step 100 $@ 2>> ${LOG} | awk -F'\t' 'NR==1{print; next}{split($1,a,"[(),]+"); print $2, a[4], a[5], $4}'
}
check(){
	local what=$1 expected=$2
	shift 2
	windows $@ > ${RESDIR}/out.txt
	printf "${expected}" > ${RESDIR}/expected.txt
	if ! cmp -s ${RESDIR}/out.txt ${RESDIR}/expected.txt; then
		problem "stats2 ${what} didn't give ${RESDIR}/expected.txt"
		diff ${RESDIR}/out.txt ${RESDIR}/expected.txt
	fi
}
H="region\tchr\tmidPos\tNsites\tFst01\n"
TEN=""
for i in 0 1 2 3 4 5 6 7 8 9; do TEN="${TEN}1 $((i*100+1)) $((i*100+100)) 100\n"; done
check "-type 2 -r 1:1-1000" "${H}${TEN}" -type 2 -r 1:1-1000
check "-type 2 -r 1" "${H}${TEN}" -type 2 -r 1
check "-type 1 -r 1:101-300" "${H}1 101 200 100\n1 201 300 100\n" -type 1 -r 1:101-300
check "-type 0 -r 1:101-300" "${H}1 200 299 100\n" -type 0 -r 1:101-300
check "-type 1 -r 2 (shorter than the window)" "${H}2 1 10 10\n" -type 1 -r 2
check "-r 1:2000-3000 (after the data)" "${H}" -r 1:2000-3000
check "-type 1 -r 1:951-3000" "${H}1 951 1000 50\n" -type 1 -r 1:951-3000

#print and stats after the end of the data
n=$(${REALSFS} fst print ${F} -r 1:2000-3000 2>> ${LOG} | wc -l | tr -d ' ')
if [[ ${n} -ne 0 ]]; then
	problem "print -r 1:2000-3000 gave ${n} sites, not 0"
fi
n=$(${REALSFS} fst print ${F} -r 1:995- 2>> ${LOG} | wc -l | tr -d ' ')
if [[ ${n} -ne 6 ]]; then
	problem "print -r 1:995- gave ${n} sites, not 6"
fi
if ! ${REALSFS} fst stats ${F} -r 1:2000-3000 > /dev/null 2>> ${LOG}; then
	problem "stats -r 1:2000-3000 exited with an error"
fi

#these must exit with 1
fails(){
	local what=$1
	shift
	${REALSFS} fst $@ > /dev/null 2>> ${LOG}
	local e=$?
	if [[ ${e} -ne 1 ]]; then
		problem "fst ${what} exited with ${e}, not 1"
	fi
}
fails "stats2 without -win and -step" stats2 ${F}
fails "stats2 -type 3" stats2 ${F} -win 100 -step 100 -type 3
fails "stats2 -r 9" stats2 ${F} -win 100 -step 100 -r 9
fails "stats -r 9" stats ${F} -r 9
fails "print -r 9" print ${F} -r 9

#the Reynolds fst for nChr 700: one site with 350 and 0 derived alleles
echo "1 1" | mksaf big1 700 350
echo "1 1" | mksaf big2 700 0
mkfst big 700 700
${REALSFS} fst print ${RESDIR}/big.fst.idx 2>> ${LOG} | cut -f3,4 > ${RESDIR}/big.txt
awk 'BEGIN{n=700; d=4.0*n*n*(2*n-1); printf "%f\t%f\n", 0.25-2*n*(n*0.5)/d, 0.25+(4.0*n*n-2*n)*(n*0.5)/d}' > ${RESDIR}/big_expected.txt
if ! cmp -s ${RESDIR}/big.txt ${RESDIR}/big_expected.txt; then
	problem "the Reynolds fst for nChr 700 is $(cat ${RESDIR}/big.txt), not $(cat ${RESDIR}/big_expected.txt)"
fi

exit ${RVAL}
