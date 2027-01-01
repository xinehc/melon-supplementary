echo "----- 3_download.sh -----"
echo "Downloading kofam ..."
## ----------------------------------------------------------------------------------------------------
mkdir -p profile/prokaryote.full profile/prokaryote.subset
wget -qN https://www.genome.jp/ftp/db/kofam/archives/2026-01-01/ko_list.gz -P profile
wget -qN https://www.genome.jp/ftp/db/kofam/archives/2026-01-01/profiles.tar.gz -P profile
gzip --force --keep -d profile/ko_list.gz
tar -xf profile/profiles.tar.gz -C profile

python -c "
import shutil
import requests
import json

with open('mg.json') as f:
    mg = json.load(f)

ko_full = set()
with open('profile/profiles/prokaryote.hal') as f:
    for line in f:
        ko_full.add(line.rstrip().split('.hmm')[0])

ko_subset = set()
with open('profile/ko_list') as f:
    next(f)
    for line in f:
        ls = line.rstrip().split('\t')
        gene = ls[-1].split('ribosomal protein ')[-1].lower()
        if ls[2] != '-' and gene in set(mg['archaea'] + mg['bacteria']):
            ko_subset.add(ls[0])

for ko in ko_subset:
    shutil.copy(f'profile/profiles/{ko}.hmm', f'profile/prokaryote.subset/{ko}.hmm')

for ko in ko_full:
    shutil.copy(f'profile/profiles/{ko}.hmm', f'profile/prokaryote.full/{ko}.hmm')
"
## ----------------------------------------------------------------------------------------------------





echo "Downloading nr ..."
## ----------------------------------------------------------------------------------------------------
ulimit -Sn 32768
source=nr
curl -s ftp://ftp.ncbi.nlm.nih.gov/blast/db/ \
    | grep '[^ ]*.gz$' -o \
    | grep ^$source \
    | xargs -P 8 -I {} wget -qN --tries=5 --waitretry=5 --retry-on-http-error=429,500,502,503,504 https://ftp.ncbi.nlm.nih.gov/blast/db/{} -P protein/$source

for file in protein/$source/*.tar.gz; do tar -xf $file -C protein/$source; done
rm -rf protein/$source/*.tar.gz

cd protein/nr
blastdbcmd -db nr -target_only -taxids 2157 > ../nr.archaea.fa
blastdbcmd -db nr -target_only -taxids 2 > ../nr.bacteria.fa

blastdbcmd -db nr -taxids 2,2157 -outfmt $'%a\t%o\t%K' | python -c "
import sys
from itertools import groupby

target = {'Bacteria', 'Archaea'}
known = target | {'Eukaryota', 'Viruses'}

with open('../nr.shared.id', 'w') as w:
    rows = (line.rstrip('\n').split('\t') for line in sys.stdin)
    for oid, group in groupby(rows, key=lambda x: x[1]):
        group = list(group)
        domains = {x[2] for x in group} & known

        if len(domains) > 1:
            for acc, _, domain in group:
                if domain in target:
                    w.write(acc + '\n')
"
cd ../..
## ----------------------------------------------------------------------------------------------------
