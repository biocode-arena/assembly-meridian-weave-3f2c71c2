"""Small functional inputs derived only from a user-supplied FASTA directory."""
import gzip
import sys
from pathlib import Path

reference = next(Path(sys.argv[1]).glob('*.fna'))
sequence = ''.join(line.strip() for line in reference.read_text().splitlines()
                   if not line.startswith('>'))
p = Path(sys.argv[2])
p.mkdir(exist_ok=True)
with gzip.open(p / 'reads one.fastq.gz', 'wt') as handle:
    for i, start in enumerate(range(0, 851, 25)):
        read = sequence[10000 + start:10000 + start + 150]
        handle.write(f'@r{i}\n{read}\n+\n' + 'I' * len(read) + '\n')
(p / 'short.tsv').write_text('sample\ttech\tfiles\ntiny\tillumina\treads one.fastq.gz\n')
with (p / 'long.fastq').open('w') as handle:
    for i, read in enumerate([sequence[10000:11000],
                              sequence[20000:20650] + 'NNNN' + sequence[30000:30650]]):
        handle.write(f'@r{i}\n{read}\n+\n' + 'I' * len(read) + '\n')
(p / 'hifi.tsv').write_text('sample\ttech\tfiles\ntiny\thifi\tlong.fastq\n')
(p / 'all.tsv').write_text('sample\ttech\tfiles\ntiny\tillumina\treads one.fastq.gz\n'
                         'tiny\thifi\tlong.fastq\ntiny\tont\tlong.fastq\n')
