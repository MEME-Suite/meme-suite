#!/usr/bin/env python
# AUTHOR: Tom Whitington
# CREATE DATE: 29 MAY 2006

import sys

# WARNING: This program assumes that stdin is structured as a fasta file
# with the correct formatting of site information for each sequence, and
# does not deal with formatting errors in an organised manner.

def main():
    sites = []
    
    # Read in the sequence description lines from stdin:
    seq_details = []
    for line in sys.stdin:
        if ((len(line) > 0) and (line[0] == ">")):
            # Line is the title of a sequence => Record sites for this seq:
            seq_toks = line.split()
            seqname = (seq_toks[0])[1:]
            site_toks = seq_toks[1:]
            for site_tok in site_toks:
                # Record each site:
                site_pos = site_tok.split(",")
                curr_site = [seqname] + site_pos
                sites.append(curr_site)

    for site in sites:
        print site[0], site[1], site[2]

main()
    
