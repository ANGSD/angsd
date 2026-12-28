#!/bin/bash
# realSFS shuffle (misc/realSFS_shuffle.cpp): the sites are put in -nblocks blocks at random, as
# window EM (-em window) does, and every block of every population is written as a saf file. It
# must:
#  - write every site that is used once, unchanged, with its chromosome and position: the sites
#    that are in all populations, in -r and in -sites, as many as window EM uses
#  - write saf files that realSFS reads and checks, with a bgzf EOF block at the end
#  - give the same files with a list of saf files, with small pieces (-maxmem), with -P 1 and -P 3,
#    and with the same -seed
#  - list the blocks of each population in X.pop0.list etc.
#  - make the directories of -outname
#  - give the same sfs with window EM from the blocks (one block at a time from disk) as window EM
#    in memory with the same -nblocks and -seed, 1D and 2D, for any -P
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

#two populations, nChr 4, 3 chromosomes of 40000 positions. Population 1 doesn't have the
#positions i with i%7==0, population 2 not those with i%5==0
for p in 1 2; do
	awk -v p=${p} 'BEGIN{m=(p==1)?7:5; for(c=1;c<=3;c++) for(i=1;i<=40000;i++){ if(i%m==0) continue; k=(i*c+p)%5; printf "%d\t%d",c,i; for(j=0;j<=4;j++) printf "\t%s",(j==k)?0:-3; print ""}}' > ${RESDIR}/p${p}.txt
	if ! ${REALSFS} text2saf ${RESDIR}/p${p}.txt -outnames ${RESDIR}/p${p} -nchr 4 -isbanded 0 >> ${LOG} 2>&1; then
		problem "text2saf exited with an error"
		exit 1
	fi
done
P1=${RESDIR}/p1.saf.idx
P2=${RESDIR}/p2.saf.idx
#population 1 as a list of two saf files, chromosome 1 and chromosomes 2 and 3
awk '$1==1' ${RESDIR}/p1.txt > ${RESDIR}/p1a.txt
awk '$1!=1' ${RESDIR}/p1.txt > ${RESDIR}/p1b.txt
for f in p1a p1b; do
	${REALSFS} text2saf ${RESDIR}/${f}.txt -outnames ${RESDIR}/${f} -nchr 4 -isbanded 0 >> ${LOG} 2>&1
done
printf "%s\n%s\n" ${RESDIR}/p1a.saf.idx ${RESDIR}/p1b.saf.idx > ${RESDIR}/p1.list
#sites: 100 to 30000 of chromosome 2
for i in $(seq 100 30000); do printf "2\t%d\n" ${i}; done > ${RESDIR}/sites.txt
${ANGSD} sites index ${RESDIR}/sites.txt >> ${LOG} 2>&1

#the files of the blocks of population i of the shuffle with -outname o, from its list
blocks(){
	grep -v "^#" $1.pop$2.list
}
#print the sites of all blocks of the populations (as print of the saf files of each block),
#sorted by chromosome and position
print_blocks(){
	local o=$1 npop=$2
	local n=$(blocks ${o} 0 | wc -l)
	for b in $(seq 1 ${n}); do
		local f=""
		for i in $(seq 0 $((npop-1))); do
			f="${f} $(blocks ${o} ${i} | sed -n ${b}p)"
		done
		${REALSFS} print ${f} 2>> ${LOG}
	done | sort -k1,1n -k2,2n
}
#runs shuffle with -outname o, the blocks must hold the sites that print gives for the saf files
#(the arguments after --)
shuffle(){
	local what=$1 o=$2 npop=$3
	shift 3
	local opts=()
	while [[ $1 != "--" ]]; do opts+=($1); shift; done
	shift
	if ! ${REALSFS} shuffle ${opts[@]} -outname ${o} > /dev/null 2> ${RESDIR}/err.txt; then
		cat ${RESDIR}/err.txt >> ${LOG}
		problem "${what} exited with an error"
		return
	fi
	cat ${RESDIR}/err.txt >> ${LOG}
	${REALSFS} print $@ 2>> ${LOG} | sort -k1,1n -k2,2n > ${RESDIR}/want.txt
	print_blocks ${o} ${npop} > ${RESDIR}/got.txt
	if [[ ! -s ${RESDIR}/want.txt ]] || ! cmp -s ${RESDIR}/want.txt ${RESDIR}/got.txt; then
		problem "${what}: the blocks don't hold the sites of the saf files ($(wc -l < ${RESDIR}/got.txt) and $(wc -l < ${RESDIR}/want.txt) sites)"
	fi
	#the same sites in the blocks of every population
	for ((i=1;i<npop;i++)); do #not seq: seq 1 0 gives 1 0 on macOS
		for b in $(seq 1 $(blocks ${o} 0 | wc -l)); do
			if ! cmp -s <(${REALSFS} print $(blocks ${o} 0 | sed -n ${b}p) 2>/dev/null | cut -f1,2) <(${REALSFS} print $(blocks ${o} ${i} | sed -n ${b}p) 2>/dev/null | cut -f1,2); then
				problem "${what}: block ${b} of population ${i} doesn't have the sites of population 0"
				break
			fi
		done
	done
}
#the files of two shuffles must be the same (the lists differ in the names of the files)
same(){
	local what=$1 a=$2 b=$3
	for f in $(ls $(dirname ${a}) | grep "^$(basename ${a})\..*\.saf\."); do
		if ! cmp -s $(dirname ${a})/${f} $(dirname ${b})/$(basename ${b})${f#$(basename ${a})}; then
			problem "${what}: ${f} differs"
			return
		fi
	done
}

O=${RESDIR}/out
shuffle "one population" ${O}/one 1 ${P1} -nblocks 7 -seed 5 -- ${P1}
shuffle "two populations" ${O}/two 2 ${P1} ${P2} -nblocks 7 -seed 5 -- ${P1} ${P2}
shuffle "a list of saf files" ${O}/list 1 ${RESDIR}/p1.list -nblocks 7 -seed 5 -- ${P1}
shuffle "-r" ${O}/r 2 ${P1} ${P2} -r 3:200-9000 -nblocks 7 -seed 5 -- ${P1} ${P2} -r 3:200-9000
shuffle "-sites" ${O}/sites 2 ${P1} ${P2} -sites ${RESDIR}/sites.txt -nblocks 7 -seed 5 -- ${P1} ${P2} -sites ${RESDIR}/sites.txt
same "a list of saf files" ${O}/one ${O}/list

#as many sites as window EM uses
window(){
	${REALSFS} $@ -m 2 -maxiter 1 -seed 5 2>&1 > /dev/null | grep "Will run optimization on nSites" | sed 's/.*nSites: \([0-9]*\).*/\1/'
}
nsites(){
	for f in $(blocks $1 0); do ${REALSFS} print_header ${f} 2>/dev/null | head -1; done | sed 's/.*nSites:\([0-9]*\).*/\1/' | awk '{s+=$1}END{print s}'
}
if [[ "$(window ${P1} ${P2})" != "$(nsites ${O}/two)" ]]; then
	problem "the blocks have $(nsites ${O}/two) sites, window EM uses $(window ${P1} ${P2})"
fi

#7 blocks of 2 populations, each block a saf file that realSFS check accepts, and that ends with
#the bgzf EOF block. The list starts with how the blocks were made
if [[ $(blocks ${O}/two 0 | wc -l) -ne 7 || $(ls ${O} | grep -c "^two\.pop[01]\.block00[0-6]\.saf\.\(idx\|gz\|pos\.gz\)$") -ne 42 ]]; then
	problem "-nblocks 7 doesn't give 7 blocks of 2 populations"
fi
if ! head -1 ${O}/two.pop1.list | grep -q "^# realSFS shuffle -nblocks 7 -seed 5: population 1 of 2"; then
	problem "the first line of the list is '$(head -1 ${O}/two.pop1.list)'"
fi
EOF_BLOCK=1f8b08040000000000ff0600424302001b0003000000000000000000
for f in $(blocks ${O}/two 0) $(blocks ${O}/two 1); do
	if ! ${REALSFS} check ${f} >> ${LOG} 2>&1; then
		problem "realSFS check of ${f} fails"
	fi
	for g in ${f%idx}gz ${f%idx}pos.gz; do
		if [[ $(tail -c 28 ${g} | od -An -tx1 | tr -d ' \n') != ${EOF_BLOCK} ]]; then
			problem "${g} doesn't end with the bgzf EOF block"
		fi
	done
done

#small pieces, other threads and the same seed give the same files, another seed other files
${REALSFS} shuffle ${P1} ${P2} -nblocks 7 -seed 5 -maxmem 0.022 -outname ${O}/small > /dev/null 2> ${RESDIR}/err.txt
cat ${RESDIR}/err.txt >> ${LOG}
if ! grep -q "pieces of at most [0-9]\{4,5\} sites" ${RESDIR}/err.txt; then
	problem "-maxmem 0.022 doesn't read the sites in pieces of fewer than 100000 sites"
fi
same "small pieces (-maxmem 0.022)" ${O}/two ${O}/small
${REALSFS} shuffle ${P1} ${P2} -nblocks 7 -seed 5 -P 1 -outname ${O}/p1 >> ${LOG} 2>&1
same "-P 1" ${O}/two ${O}/p1
${REALSFS} shuffle ${P1} ${P2} -nblocks 7 -seed 5 -P 3 -outname ${O}/p3 >> ${LOG} 2>&1
same "-P 3" ${O}/two ${O}/p3
${REALSFS} shuffle ${P1} ${P2} -nblocks 7 -seed 6 -outname ${O}/seed6 >> ${LOG} 2>&1
if cmp -s ${O}/two.pop0.block000.saf.gz ${O}/seed6.pop0.block000.saf.gz; then
	problem "-seed 5 and -seed 6 give the same blocks"
fi
${REALSFS} shuffle ${P1} -nblocks 7 -seed 0 -outname ${O}/seed0 > /dev/null 2> ${RESDIR}/err.txt
cat ${RESDIR}/err.txt >> ${LOG}
if ! grep -q "Using [0-9-]* as seed" ${RESDIR}/err.txt; then
	problem "-seed 0 doesn't say the seed it uses"
fi
#the directories of -outname are made
rm -rf ${RESDIR}/new
${REALSFS} shuffle ${P1} -nblocks 7 -seed 5 -outname ${RESDIR}/new/a/b/x >> ${LOG} 2>&1
if [[ ! -s ${RESDIR}/new/a/b/x.pop0.list ]]; then
	problem "the directories of -outname ${RESDIR}/new/a/b/x are not made"
fi

#window EM from the blocks on disk gives the same sfs as window EM in memory
for P in 1 3; do
	${REALSFS} ${P1} ${P2} -em window -nblocks 7 -seed 5 -P ${P} > ${RESDIR}/mem2d.sfs 2>> ${LOG}
	${REALSFS} ${O}/two.pop0.list ${O}/two.pop1.list -em window -P ${P} > ${RESDIR}/disk2d.sfs 2>> ${LOG}
	if [[ ! -s ${RESDIR}/mem2d.sfs ]] || ! cmp -s ${RESDIR}/mem2d.sfs ${RESDIR}/disk2d.sfs; then
		problem "window EM from the blocks of two populations gives another sfs than in memory (-P ${P})"
	fi
done
for w in "" "-winblocks 3"; do
	${REALSFS} ${P1} -em window -nblocks 7 -seed 5 ${w} > ${RESDIR}/mem1d.sfs 2>> ${LOG}
	${REALSFS} ${O}/one.pop0.list -em window ${w} > ${RESDIR}/disk1d.sfs 2>> ${LOG}
	if [[ ! -s ${RESDIR}/mem1d.sfs ]] || ! cmp -s ${RESDIR}/mem1d.sfs ${RESDIR}/disk1d.sfs; then
		problem "window EM from the blocks of one population gives another sfs than in memory (${w})"
	fi
done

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
fails "an empty block" "block [0-9]* has no sites" ${P1} -outname ${O}/x -nblocks 20 -r 3:200-210
if ls ${O}/x.pop0.list > /dev/null 2>&1; then
	problem "a shuffle that exits with an error writes the list"
fi
#the blocks are only for window EM, from one run of shuffle, all populations in their order
L0=${O}/two.pop0.list
L1=${O}/two.pop1.list
fail_em(){
	local what=$1 msg=$2
	shift 2
	${REALSFS} $@ > ${RESDIR}/out.txt 2> ${RESDIR}/err.txt
	local e=$?
	cat ${RESDIR}/err.txt >> ${LOG}
	if [[ ${e} -ne 1 ]]; then
		problem "${what} exited with ${e}, not 1"
	elif ! grep -q -- "${msg}" ${RESDIR}/err.txt; then
		problem "${what} doesn't say '${msg}'"
	fi
}
fail_em "the blocks without -em window" "can only be used with -em window" ${L0} ${L1}
fail_em "print of the blocks" "can only be used with -em window" print ${L0}
for opt in "-nblocks 7" "-seed 5" "-r 1" "-sites ${RESDIR}/sites.txt" "-nsites 100" "-bootstrap 2"; do
	fail_em "the blocks with ${opt}" "can't be used with the blocks of realSFS shuffle" ${L0} ${L1} -em window ${opt}
done
fail_em "the populations in another order" "must be the lists of one run of realSFS shuffle" ${L1} ${L0} -em window
fail_em "one of two populations" "must be the lists of one run of realSFS shuffle" ${L0} -em window
fail_em "blocks of two runs" "must be the lists of one run of realSFS shuffle" ${L0} ${O}/seed6.pop1.list -em window
fail_em "the blocks with a saf file" "can't be used with other saf files" ${O}/one.pop0.list ${P2} -em window

exit ${RVAL}
