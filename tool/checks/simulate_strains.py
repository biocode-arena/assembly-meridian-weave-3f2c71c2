"""Development-only two-strain control derived from a supplied reference record."""
import random
import sys
from pathlib import Path

reference = Path(sys.argv[1])
output = Path(sys.argv[2])
probability = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
parts = []
for line in reference.read_text().splitlines():
    if line.startswith('>'):
        if parts:
            break
    else:
        parts.append(line.strip())
sequence = ''.join(parts)
rng = random.Random(29713)
alternate = list(sequence)
changes = 0
for i, base in enumerate(sequence):
    if base in 'ACGT' and rng.random() < probability:
        alternate[i] = rng.choice('ACGT'.replace(base, ''))
        changes += 1
output.mkdir(exist_ok=True)
for name, bases in [('parent', sequence), ('variant', ''.join(alternate))]:
    with (output / (name + '.fna')).open('w') as handle:
        handle.write('>' + name + '\n')
        for start in range(0, len(bases), 80):
            handle.write(bases[start:start + 80] + '\n')
print(len(sequence), changes)
