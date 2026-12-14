echo "----- 2_download.sh -----"
echo "Downloading GTDB assemblies ..."
## ----------------------------------------------------------------------------------------------------
find assembly/fna -maxdepth 1 -name '*.id' | sort | xargs -P 8 -I {} bash -c '
    wget -i ${1} -qN --tries=5 --waitretry=5 --retry-on-http-error=429,500,502,503,504 -P ${1%.id};
    while IFS= read -r url; do
        file=${1%.id}/${url##*/}
        [[ -z $url || -s $file ]] || printf "%s\n" "$file"
    done < "$1"
    find ${1%.id} -maxdepth 1 -name "*.fna.gz" | sort | xargs cat > ${1%.id}.fna.gz;
' - {} > assembly/missing_files.txt

expected_count=$(head -n 1 assembly/assertion.tsv)
file_count=$(find assembly/fna -mindepth 2 -name '*.fna.gz' | wc -l | xargs)
if (( file_count != expected_count )) || [[ -s assembly/missing_files.txt ]]; then
    echo "Found $file_count files, expected $expected_count. See assembly/missing_files.txt for missing or empty downloads."
fi
## ----------------------------------------------------------------------------------------------------





echo "Creating accession to assembly mapping ..."
## ----------------------------------------------------------------------------------------------------
python -c "
import glob
import os
import gzip
import pandas as pd
import multiprocessing
multiprocessing.set_start_method('fork', force=True)

from tqdm.contrib.concurrent import process_map

def parse_file(file):
    lines = []
    with gzip.open(file, 'rt') as f:
        for line in f:
            if line[0] == '>':
                lines.append([line[1:].split()[0], '_'.join(os.path.basename(file).split('_')[:2])])
    return lines

pd.DataFrame([
    x for y in process_map(parse_file, glob.glob('assembly/fna/**/*.fna.gz'), max_workers=32, chunksize=1, leave=False) for x in y
], columns=['accession', 'assembly']).to_csv('assembly/accession2assembly.tsv', sep='\t', index=False, header=None)
"
## ----------------------------------------------------------------------------------------------------
