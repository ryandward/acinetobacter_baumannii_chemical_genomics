alias awk='awk -vFS='\''\t'\'' -vOFS='\''\t'\'
alias sort='sort -t$'\''\t'\'

#put stuff in places

#where to find the things you just put in the places
READS_DIRECTORY="/mnt/bigdata/linuxhome/ryan.d.ward/experiment_33361"
MAIN_DIRECTORY="/mnt/bigdata/linuxhome/ryan.d.ward/experiment_33361"
GUIDE_STATS="$MAIN_DIRECTORY/guide_stats"
ANNOTATIONS_FASTA="$MAIN_DIRECTORY/barcodes.fasta" # warning file doesn't exit til next line

mkdir $GUIDE_STATS

# programmatically define forward and reverse, then automatically assign a name
ls $READS_DIRECTORY/*fastq.gz |
sort -V |
awk 'match($0, /[^\/]*?_S/) {
	name[FNR] = substr($0, RSTART, RLENGTH-2)}
	FNR % 2 == 1 {
		fwd = $0}
	FNR % 2 == 0 {
		rev = $0;
		if(name[FNR] == name[FNR-1]){
			print "bbduk.sh in1="fwd" in2="rev" k=20 mm=f hdist=0 stats='$GUIDE_STATS'/"name[FNR]".tsv rename fbm int=f ref='$ANNOTATIONS_FASTA'"}
		else{
			print "#"fwd" and "rev" are not compatible."
		}}' > $MAIN_DIRECTORY/barcoder.sh

# run bbduk counter
export PATH=$PATH:/home/glbrc.org/ryan.d.ward/bin/bbmap/

parallel -j8 'echo {} | sh' :::: $MAIN_DIRECTORY/barcoder.sh

cd $GUIDE_STATS

# aggregate counts into one file
for i in *tsv; do
	awk '$0!~"#"{print $1, $2, FILENAME}' $i;
done |
sed 's/\.tsv//g' |
sort -k1,1V -k3,3V > overall_stats.tsv
