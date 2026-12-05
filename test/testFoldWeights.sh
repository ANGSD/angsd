#!/bin/bash
# realSFS -fold 1 maps every bin of the unfolded sfs to a parameter (mapping),
# a weight and keep. Bins with frequency > 1/2 are folded into their mirror
# n-b. Bins with frequency exactly 1/2 are not folded, so each of them is the
# only bin using its parameter and must have weight 2. With 2 or more
# populations that is every bin on b0+b1+... = (n0+n1+...)/2, not only the
# middle bin. They used to get weight 1, which pulled the folded 2d sfs away
# from these bins at low depth.
# Checks the output of 'realSFS bins -remapping 1' for 1, 2 and 3 populations
# with even and odd numbers of chromosomes.
# Runs on the samples in bamlikes/ with -doSaf 1 (thetacat/ref.fa as -anc).
#
# ./testFoldWeights.sh angsd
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

RESDIR=foldweights/test_results
rm -rf ${RESDIR}
mkdir -p ${RESDIR}

RVAL=0

problem(){
	echo "--------------"
	echo "Problem with realSFS -fold weights: $1"
	echo "--------------"
	cat ${LOG}
	echo "--------------"
	RVAL=1
}

head -1 bamlikes/bam.filelist > ${RESDIR}/one.filelist

#d2: 2 diploids (nChr 4), d1: 1 diploid (nChr 2), h1: 1 haploid (nChr 1)
for args in "d2 bamlikes/bam.filelist" "d1 ${RESDIR}/one.filelist" "h1 ${RESDIR}/one.filelist -isHap 1"; do
	set -- ${args}
	name=$1
	shift
	if ! ${ANGSD} -bam $@ -GL 1 -doSaf 1 -anc thetacat/ref.fa -out ${RESDIR}/${name} >> ${LOG} 2>&1; then
		problem "-doSaf for ${name} exited with an error"
		exit 1
	fi
done
nchr_of(){ case $1 in d2) echo 4;; d1) echo 2;; h1) echo 1;; esac; }

#check every bin of 'realSFS bins -fold FOLD -remapping 1' against the rule
#arguments: fold, then the saf names
check(){
	local fold=$1
	shift
	local safs="" nchr=""
	for s in $@; do
		safs="${safs} ${RESDIR}/${s}.saf.idx"
		nchr="${nchr} $(nchr_of $s)"
	done
	local out=${RESDIR}/bins_fold${fold}_$(echo $@ | tr ' ' '_').txt
	if ! ${REALSFS} bins -fold ${fold} -remapping 1 ${safs} > ${out} 2>>${LOG}; then
		problem "realSFS bins -fold ${fold} with ($@) exited with an error"
		return
	fi
	local msg
	msg=$(awk -v fold=${fold} -v nchr="${nchr}" '
		BEGIN{npop=split(nchr, n, " "); dim=1; S=0
			for(i=1;i<=npop;i++){dim*=n[i]+1; S+=n[i]}}
		{
			l=NR-1; r=l; s=0
			for(i=npop;i>=1;i--){b=r%(n[i]+1); r=int(r/(n[i]+1)); s+=b}
			emap=l; ew=1; ek=1
			if(fold && 2*s>S){emap=dim-1-l; ek=0}
			if(fold && 2*s==S) ew=2
			if($1!=emap || $2!=ew || $3!=ek){
				printf "bin %d (sum %d of %d): got map=%s weight=%s keep=%s, expected %d %d %d\n", l, s, S, $1, $2, $3, emap, ew, ek
				bad++
			}
		}
		END{if(NR!=dim) printf "got %d bins, expected %d\n", NR, dim; else if(bad) exit 1}' ${out})
	if [[ -n "${msg}" ]]; then
		echo "${msg}" >> ${LOG}
		problem "realSFS bins -fold ${fold} with nChr (${nchr# }) has wrong mapping/weight/keep"
	fi
}

#1 pop: even and odd; 2 pops: even/even (equal and unequal), odd/odd (no
#middle bin), even/odd (no bins with frequency 1/2); 3 pops
for pops in "d2" "h1" "d2 d2" "d2 d1" "h1 h1" "d2 h1" "d1 d1 d1"; do
	check 1 ${pops}
	check 0 ${pops}
done

exit ${RVAL}
