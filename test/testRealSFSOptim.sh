#!/bin/bash
# The sfs estimation in realSFS (misc/realSFS_optim.cpp). It used to:
#  - stop after the first chromosome with -nSites when a block of sites ended
#    at the end of a chromosome
#  - add an empty chromosome for -resample_chr when there were fewer sites
#    than expected (-sites, or sites that are not in all populations)
#  - write past its buffer for -resample_chr with -nSites
#  - overflow the stack for -m 0 with a large sfs (101^3 values)
#  - on ctrl+c write an sfs from part of the sites with exit 0. Now the sfs of
#    the last whole EM iteration is written and it exits with 1
# And window EM (-em window): the same sites in the blocks, 2d, -fold,
# -bootstrap, the same result for the same -seed and any -P, close to the
# accelerated EM, a site with a likelihood of 0, ctrl+c, and errors for bad -em, -m, -nblocks, -winblocks and
# -maxiter
# The saf files are made with text2saf.
#
# ./testRealSFSOptim.sh angsd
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

RESDIR=realsfsoptim/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with the realSFS sfs estimation: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

#NAME NCHR: a saf from the text in NAME.txt
mksaf(){
	if ! ${REALSFS} text2saf ${RESDIR}/$1.txt -outnames ${RESDIR}/$1 -nchr $2 -isbanded 0 >> ${LOG} 2>&1; then
		problem "text2saf of $1 exited with an error"
		exit 1
	fi
}
#a: chromosomes 1, 2 and 3 with 10 sites each, nChr 4. b: the same without position 5
for c in 1 2 3; do
	seq 1 10 | awk -v c=${c} '{k=($1+c)%5; printf "%s\t%s", c, $1; for(i=0;i<=4;i++) printf "\t%s", (i==k)?0:-3; print ""}'
done > ${RESDIR}/a.txt
awk '$2!=5' ${RESDIR}/a.txt > ${RESDIR}/b.txt
mksaf a 4
mksaf b 4
A=${RESDIR}/a.saf.idx
B=${RESDIR}/b.saf.idx

#the number of sites in each sfs that realSFS writes
sums(){
	${REALSFS} $@ 2>> ${LOG} | awk '{s=0; for(i=1;i<=NF;i++) s+=$i; printf "%.0f ", s} END{print ""}'
}
check(){
	local what=$1 expected=$2
	shift 2
	local got=$(sums $@)
	if [[ "${got}" != "${expected}" ]]; then
		problem "${what} gave sfs with '${got}' sites, not '${expected}'"
	fi
}
check "no -nSites" "30 " ${A} -m 1 -seed -1
check "-nSites 10" "10 10 10 " ${A} -nSites 10 -m 1 -seed -1
check "-nSites 15" "15 15 " ${A} -nSites 15 -m 1 -seed -1
check "-nSites 7" "7 7 7 7 2 " ${A} -nSites 7 -m 1 -seed -1
check "-r 2 -nSites 5" "5 5 " ${A} -r 2 -nSites 5 -m 1 -seed -1
if ! cmp -s <(${REALSFS} ${A} -em accel -seed 3 2>/dev/null) <(${REALSFS} ${A} -m 1 -seed 3 2>/dev/null); then
	problem "-em accel and -m 1 gave different sfs"
fi
if ! cmp -s <(${REALSFS} ${A} -em em -seed 3 2>/dev/null) <(${REALSFS} ${A} -emaccl 0 -seed 3 2>/dev/null); then
	problem "-em em and -emaccl 0 gave different sfs"
fi
check "-em window" "30 " ${A} -em window -seed 3
if ! cmp -s <(${REALSFS} ${A} -em window -seed 3 2>/dev/null) <(${REALSFS} ${A} -m 2 -seed 3 2>/dev/null); then
	problem "-m 2 and -em window gave different sfs"
fi
check "-em window -nblocks 1" "30 " ${A} -em window -nblocks 1 -seed 3
check "-em window -nSites 10" "10 10 10 " ${A} -em window -nSites 10 -seed 3
check "-em window 2d" "27 " ${A} ${B} -em window -nblocks 4 -seed 3
check "-em window 2d -fold 1" "27 " ${A} ${B} -em window -fold 1 -seed 3
check "-em window -bootstrap 2" "30 30 " ${A} -em window -bootstrap 2 -seed 3
check "-em window -bootstrap 2 -resample_chr 1" "27 27 " ${A} ${B} -em window -bootstrap 2 -resample_chr 1 -seed 3
for a in "-em foo" "-m 3" "-m -1" "-m x" "-m 1x" "-emaccl 3" "-em window -nblocks 0" "-em window -nblocks 65536" "-em window -nblocks 10 -winblocks 11" "-em window -winblocks 0" "-em window -maxiter 0"; do
	${REALSFS} ${A} ${a} > /dev/null 2>> ${LOG}
	e=$?
	if [[ ${e} -ne 1 ]]; then
		problem "'${a}' exited with ${e}, not 1"
	fi
done

#-resample_chr must draw 3 chromosomes with 9 sites (b doesn't have position 5)
${REALSFS} ${A} ${B} -m 1 -bootstrap 3 -resample_chr 1 -seed 1 2>&1 > /dev/null | grep "Resampled" > ${RESDIR}/resampled.txt
n=$(grep -c "Resampled 3 chromosomes to get 27 total sites" ${RESDIR}/resampled.txt)
if [[ ${n} -ne 3 ]]; then
	problem "-resample_chr with 2 populations didn't resample 3 chromosomes with 27 sites: $(cat ${RESDIR}/resampled.txt)"
fi
#and 3 chromosomes with -sites on all of them
printf "1\t1\n1\t2\n2\t1\n3\t1\n" > ${RESDIR}/sites.txt
${ANGSD} sites index ${RESDIR}/sites.txt >> ${LOG} 2>&1
n=$(${REALSFS} ${A} -sites ${RESDIR}/sites.txt -m 1 -bootstrap 3 -resample_chr 1 -seed 1 2>&1 > /dev/null | grep -c "Resampled 3 chromosomes")
if [[ ${n} -ne 3 ]]; then
	problem "-resample_chr with -sites didn't resample 3 chromosomes"
fi
${REALSFS} ${A} -m 1 -nSites 15 -bootstrap 2 -resample_chr 1 > /dev/null 2> ${RESDIR}/err.txt
e=$?
cat ${RESDIR}/err.txt >> ${LOG}
if [[ ${e} -ne 1 ]] || ! grep -q "Cannot use -resample_chr with -nSites" ${RESDIR}/err.txt; then
	problem "-resample_chr with -nSites exited with ${e}, not 1 and a message"
fi

#-m 0 and -m 1 for 3 populations with nChr 100 (101^3 values in the sfs)
for p in 1 2 3; do
	seq 1 3 | awk -v p=${p} '{printf "1\t%s", $1; for(i=0;i<=100;i++) printf "\t%s", (i==($1*p*7)%101)?0:-3; print ""}' > ${RESDIR}/big${p}.txt
	mksaf big${p} 100
done
for m in 0 1; do
	if ! ${REALSFS} ${RESDIR}/big1.saf.idx ${RESDIR}/big2.saf.idx ${RESDIR}/big3.saf.idx -m ${m} -maxiter 2 -P 1 > ${RESDIR}/big.sfs 2>> ${LOG}; then
		problem "-m ${m} with 101^3 values in the sfs exited with an error"
	fi
done

#window EM: the same sfs for the same seed with any -P (also 2d, -fold 1 and -bootstrap), and
#close to the accelerated EM
seq 1 20000 | awk '{srand($1); k=int(rand()*21); printf "1\t%s", $1; for(i=0;i<=20;i++) printf "\t%s", (i==k)?0:-2; print ""}' > ${RESDIR}/long.txt
mksaf long 20
L=${RESDIR}/long.saf.idx
seq 1 20000 | awk '{srand($1+7); k=int(rand()*11); printf "1\t%s", $1; for(i=0;i<=10;i++) printf "\t%s", (i==k)?0:-2; print ""}' > ${RESDIR}/long2.txt
mksaf long2 10
L2=${RESDIR}/long2.saf.idx
for a in "${L}" "${L} ${L2}" "${L} ${L2} -fold 1" "${L} -bootstrap 2"; do
	${REALSFS} ${a} -em window -seed 5 -P 3 > ${RESDIR}/w1.sfs 2>> ${LOG}
	${REALSFS} ${a} -em window -seed 5 -P 1 > ${RESDIR}/w2.sfs 2>> ${LOG}
	if ! cmp -s ${RESDIR}/w1.sfs ${RESDIR}/w2.sfs; then
		problem "-em window -seed 5 gave different sfs with -P 3 and -P 1 for '${a}'"
	fi
done
${REALSFS} ${L} -em window -seed 5 > ${RESDIR}/w1.sfs 2>> ${LOG}
${REALSFS} ${L} -m 1 -seed 5 -maxiter 1000 > ${RESDIR}/accl.sfs 2>> ${LOG}
d=$(paste <(tr ' ' '\n' < ${RESDIR}/w1.sfs) <(tr ' ' '\n' < ${RESDIR}/accl.sfs) | awk 'NF==2{d+=($1>$2?$1-$2:$2-$1); s+=$2} END{printf "%d", (50*d/s>2)}')
if [[ "${d}" != "0" ]]; then
	problem "-em window differs from the accelerated EM in more than 2% of the sites"
fi

#window EM can make a value of the sfs exactly 0 and a later site then has a likelihood of 0 (it
#used to make the whole sfs nan, as in 2d at high depth). z: 1000 sites with 0 derived alleles,
#then 1 with 1. With 1 block in the window the blocks before the last one make the sfs (1,0,0)
for i in $(seq 1 1000); do printf "1\t%s\t0\t-inf\t-inf\n" ${i}; done > ${RESDIR}/z.txt
printf "1\t1001\t-inf\t0\t-inf\n" >> ${RESDIR}/z.txt
mksaf z 2
Z=${RESDIR}/z.saf.idx
for a in "${Z}" "${Z} ${Z}" "${Z} ${Z} -fold 1" "${Z} ${Z} ${Z}"; do
	${REALSFS} ${a} -em window -nblocks 10 -winblocks 1 -seed 1 -maxiter 3 > ${RESDIR}/z.sfs 2> ${RESDIR}/err.txt
	e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 0 ]] || grep -q nan ${RESDIR}/z.sfs || grep "^\[epoch" ${RESDIR}/err.txt | grep -q nan; then
		problem "a site with a likelihood of 0 in window EM gave exit ${e} or nan for '${a}'"
	fi
	if ! grep -q "the sfs gave it a likelihood of 0" ${RESDIR}/err.txt; then
		problem "no warning for a site with a likelihood of 0 in window EM for '${a}'"
	fi
done

#ctrl+c during the EM: the sfs of the last whole iteration, its likelihood, and exit 1
for m in "-m 0" "-m 1" "-em window"; do
	${REALSFS} ${RESDIR}/long.saf.idx ${m} -tole 0 -maxiter 100000000 -P 1 > ${RESDIR}/int.sfs 2> ${RESDIR}/err.txt &
	pid=$!
	sleep 2
	kill -INT ${pid}
	wait ${pid}
	e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 1 ]]; then
		problem "ctrl+c with ${m} exited with ${e}, not 1"
	fi
	n=$(awk '{s=0; for(i=1;i<=NF;i++) s+=$i; printf "%.0f ", s}' ${RESDIR}/int.sfs)
	if [[ "${n}" != "20000 " ]]; then
		problem "ctrl+c with ${m} wrote sfs with '${n}' sites, not one with 20000"
	fi
	#window EM gives the log likelihood of the epoch, the sum over the blocks each with its own sfs (as winsfs)
	if [[ "${m}" == -em* ]]; then
		continue
	fi
	lik=$(grep "Interrupted: the sfs is from" ${RESDIR}/err.txt | sed 's/.*(likelihood \([-0-9.]*\)).*/\1/')
	startlik=$(${REALSFS} ${RESDIR}/long.saf.idx -sfs ${RESDIR}/int.sfs -m 1 -maxiter 0 -P 1 2>&1 > /dev/null | grep "^startlik=" | cut -d= -f2)
	if [[ -z "${lik}" || "${lik}" != "${startlik}" ]]; then
		problem "ctrl+c with ${m} gave likelihood '${lik}', but the written sfs has '${startlik}'"
	fi
done

exit ${RVAL}
