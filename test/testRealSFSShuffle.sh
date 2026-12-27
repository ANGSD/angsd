#!/bin/bash
# realSFS shuffle (misc/realSFS_shuffle.cpp): the sites are put in -nblocks blocks at random, as
# window EM (-em window) does. It writes the number of sites of every block, it must:
#  - use the sites that are in all populations, in -r and in -sites, as many as window EM uses
#  - give the same blocks with small pieces (-maxmem) as with one piece per chromosome
#  - give the same blocks with the same -seed
#  - make the directories of -outname
#  - exit with 1 and say why for wrong options
# The saf files are made with text2saf.
#
# ./testRealSFSShuffle.sh angsd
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

RESDIR=realsfsshuffle/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS shuffle: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

#two populations, nChr 4, 3 chromosomes of 40000 positions. Population p doesn't have the
#positions i with i*p%7==0, so they have different sites
for p in 1 2; do
	awk -v p=${p} 'BEGIN{for(c=1;c<=3;c++) for(i=1;i<=40000;i++){ if((i*p)%7==0) continue; k=(i*c+p)%5; printf "%d\t%d",c,i; for(j=0;j<=4;j++) printf "\t%s",(j==k)?0:-3; print ""}}' > ${RESDIR}/p${p}.txt
	if ! ${REALSFS} text2saf ${RESDIR}/p${p}.txt -outnames ${RESDIR}/p${p} -nchr 4 -isbanded 0 >> ${LOG} 2>&1; then
		problem "text2saf exited with an error"
		exit 1
	fi
done
P1=${RESDIR}/p1.saf.idx
P2=${RESDIR}/p2.saf.idx
#a population as a list of two saf files, chromosome 1 and chromosomes 2 and 3
awk '$1==1' ${RESDIR}/p1.txt > ${RESDIR}/p1a.txt
awk '$1!=1' ${RESDIR}/p1.txt > ${RESDIR}/p1b.txt
for f in p1a p1b; do
	${REALSFS} text2saf ${RESDIR}/${f}.txt -outnames ${RESDIR}/${f} -nchr 4 -isbanded 0 >> ${LOG} 2>&1
done
printf "%s\n%s\n" ${RESDIR}/p1a.saf.idx ${RESDIR}/p1b.saf.idx > ${RESDIR}/p1.list
#sites: 100 to 30000 of chromosome 2
for i in $(seq 100 30000); do printf "2\t%d\n" ${i}; done > ${RESDIR}/sites.txt
${ANGSD} sites index ${RESDIR}/sites.txt >> ${LOG} 2>&1

#shuffle writes the sites of every block to out (block and sites), the sum must be want
shuffle(){
	local what=$1 out=$2 want=$3
	shift 3
	if ! ${REALSFS} shuffle $@ > ${out} 2> ${RESDIR}/err.txt; then
		cat ${RESDIR}/err.txt >> ${LOG}
		problem "${what} exited with an error"
		return
	fi
	cat ${RESDIR}/err.txt >> ${LOG}
	local got=$(awk '{s+=$2}END{print s+0}' ${out})
	if [[ "${got}" != "${want}" ]]; then
		problem "${what} has ${got} sites in the blocks, not ${want}"
	fi
}
#the sites in both populations, and the sites window EM uses
both=$(awk '(($2*1)%7!=0)&&(($2*2)%7!=0)' ${RESDIR}/p1.txt | wc -l)
window(){
	${REALSFS} $@ -m 2 -maxiter 1 -seed 5 2>&1 > /dev/null | grep "Will run optimization on nSites" | sed 's/.*nSites: \([0-9]*\).*/\1/'
}
one=$(wc -l < ${RESDIR}/p1.txt)
if [[ "$(window ${P1})" != "${one}" || "$(window ${P1} ${P2})" != "${both}" ]]; then
	problem "window EM doesn't use ${one} and ${both} sites"
fi
O=${RESDIR}/out
shuffle "one population" ${RESDIR}/one.txt ${one} ${P1} -outname ${O}/x -nblocks 7 -seed 5
shuffle "two populations" ${RESDIR}/two.txt ${both} ${P1} ${P2} -outname ${O}/x -nblocks 7 -seed 5
shuffle "a list of saf files" ${RESDIR}/list.txt ${one} ${RESDIR}/p1.list -outname ${O}/x -nblocks 7 -seed 5
shuffle "-r" ${RESDIR}/r.txt $(awk '$1==3&&$2>=200&&$2<=900' ${RESDIR}/p1.txt | wc -l) ${P1} -r 3:200-900 -outname ${O}/x -nblocks 7 -seed 5
shuffle "-sites" ${RESDIR}/sites.txt.out $(awk '$1==2&&$2>=100&&$2<=30000&&($2*2)%7!=0' ${RESDIR}/p1.txt | wc -l) ${P1} ${P2} -sites ${RESDIR}/sites.txt -outname ${O}/x -nblocks 7 -seed 5
if [[ $(wc -l < ${RESDIR}/two.txt) -ne 7 ]]; then
	problem "-nblocks 7 doesn't give 7 blocks"
fi
if ! cmp -s ${RESDIR}/one.txt ${RESDIR}/list.txt; then
	problem "a list of saf files gives other blocks than one saf file with the same sites"
fi

#small pieces give the same blocks
shuffle "small pieces" ${RESDIR}/small.txt ${both} ${P1} ${P2} -outname ${O}/x -nblocks 7 -seed 5 -maxmem 0.02
if ! grep -q "pieces of at most [0-9]\{5\} sites" ${RESDIR}/err.txt; then
	problem "-maxmem 0.02 doesn't read the sites in pieces of fewer than 100000 sites"
fi
if ! cmp -s ${RESDIR}/two.txt ${RESDIR}/small.txt; then
	problem "-maxmem 0.02 (small pieces) gives other blocks than -maxmem 8"
fi
#the same seed gives the same blocks, another seed other blocks
shuffle "-seed 5 again" ${RESDIR}/again.txt ${both} ${P1} ${P2} -outname ${O}/x -nblocks 7 -seed 5 -P 2
shuffle "-seed 6" ${RESDIR}/seed6.txt ${both} ${P1} ${P2} -outname ${O}/x -nblocks 7 -seed 6
if ! cmp -s ${RESDIR}/two.txt ${RESDIR}/again.txt; then
	problem "the same -seed gives other blocks"
fi
if cmp -s ${RESDIR}/two.txt ${RESDIR}/seed6.txt; then
	problem "-seed 5 and -seed 6 give the same blocks"
fi
shuffle "-seed 0" ${RESDIR}/seed0.txt ${one} ${P1} -outname ${O}/x -nblocks 7 -seed 0
if ! grep -q "Using [0-9-]* as seed" ${RESDIR}/err.txt; then
	problem "-seed 0 doesn't say the seed it uses"
fi
#the directories of -outname are made
rm -rf ${RESDIR}/new
shuffle "new directories" ${RESDIR}/dirs.txt ${one} ${P1} -outname ${RESDIR}/new/a/b/x -nblocks 7 -seed 5
if [[ ! -d ${RESDIR}/new/a/b ]]; then
	problem "the directories of -outname ${RESDIR}/new/a/b/x are not made"
fi

#these must exit with 1 and say why
fails(){
	local what=$1 msg=$2
	shift 2
	${REALSFS} shuffle $@ > ${RESDIR}/out.txt 2> ${RESDIR}/err.txt
	local e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 1 ]]; then
		problem "${what} exited with ${e}, not 1"
	elif ! grep -q -- "${msg}" ${RESDIR}/err.txt; then
		problem "${what} doesn't say '${msg}'"
	fi
}
fails "no -outname" "Must supply -outname" ${P1}
fails "no saf files" "Must supply at least one saf.idx file" -outname ${O}/x
fails "-nblocks 0" "-nblocks must be from 1 to 65535" ${P1} -outname ${O}/x -nblocks 0
fails "-nblocks 65536" "-nblocks must be from 1 to 65535" ${P1} -outname ${O}/x -nblocks 65536
for opt in -fold -bootstrap -nsites -m -em -sfs -tole -maxiter -winblocks; do
	fails "${opt}" "${opt} is not an option of realSFS shuffle" ${P1} -outname ${O}/x ${opt} 1
done
fails "-maxmem without a value" "Option -maxmem needs a value" ${P1} -outname ${O}/x -maxmem
fails "-maxmem abc" "-maxmem must be a number of GB larger than 0" ${P1} -outname ${O}/x -maxmem abc
fails "-maxmem 0" "-maxmem must be a number of GB larger than 0" ${P1} -outname ${O}/x -maxmem 0
fails "too little -maxmem" "is too little for 7 blocks" ${P1} -outname ${O}/x -nblocks 7 -maxmem 0.001
fails "-outname in a file" "of -outname is not a directory" ${P1} -outname ${P1}/x

exit ${RVAL}
