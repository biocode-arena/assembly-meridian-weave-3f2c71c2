#!/usr/bin/env python3
import gzip,sys,shutil
p=sys.argv[1]
with (gzip.open(p,'rb') if p.endswith('.gz') else open(p,'rb')) as f:
    shutil.copyfileobj(f,sys.stdout.buffer,4*1024*1024)
