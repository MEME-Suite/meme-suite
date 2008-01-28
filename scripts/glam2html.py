#!@WHICHPYTHON@
# Read GLAM2 output: write an HTML version of it
import fileinput, os, tempfile

version = ''
commandline = ''
alphabet = '?'
alignments = []
freq_matrices = []
state = 0

for line in fileinput.input():
    fields = line.split()

    if state == 0:
        if line.startswith('Version'):
            version = line
        elif line.find('glam2') != -1:
            commandline = line
        elif line.startswith('Residue counts'):
            if len(fields) == 4 + 3:
                alphabet = 'n'
		alen = 4
            elif len(fields) == 20 + 3:
                alphabet = 'p'
		alen = 20
            state += 1

    elif state == 1:
        if len(fields) > 1 and fields[0] == 'Score:':
            score = fields[1]
            columns = int(fields[3])
            sequences = int(fields[5])
            state += 1

    elif state == 2:
        if len(fields) == 1:
            keypos = fields[0]
            aln = []
            alignments.append([score, keypos, aln])
            state += 1

    elif state == 3:
        if len(fields) == 6:
            assert len(fields[2]) == len(keypos)
            aln.append(fields)
        else:
            state += 1

    elif state == 4:
	if len(fields) == alen + 3 and fields[alen] == 'Del':
            ipos = 0
            pspm = []
            freq_matrices.append([pspm, columns, sequences]) 
            state += 1

    elif state == 5:
	if len(fields) == alen + 2:
            pspm.append(fields[:alen])
	    ipos += 1
            if ipos == columns:
                state = 1
    

assert len(alignments) > 0

# print the HTML header:
print '<html>'
print '<head>'
print '<title>GLAM2</title>'
print '<style type="text/css">'
print 'body {background: #D5F0FF}'
print 'th {text-align: left}'
print 'td.kk {font-family: monospace; font-weight: bold}'
print 'td.jj {font-family: monospace; color: gray}'
if alphabet == 'n':  # nucleotide colors, copied from MEME:
    print 'td.a {color: red}'
    print 'td.c {color: blue}'
    print 'td.g {color: orange}'
    print 'td.t {color: green}'
elif alphabet == 'p':  # amino-acid colors, copied from MEME:
    print 'td.N {color: green}'
    print 'td.Q {color: green}'
    print 'td.S {color: green}'
    print 'td.T {color: green}'
    print 'td.D {color: magenta}'
    print 'td.E {color: magenta}'
    print 'td.K {color: red}'
    print 'td.R {color: red}'
    print 'td.H {color: pink}'
    print 'td.G {color: orange}'
    print 'td.P {color: yellow}'
    print 'td.Y {color: turquoise}'
    print 'td.A {color: blue}'
    print 'td.C {color: blue}'
    print 'td.F {color: blue}'
    print 'td.I {color: blue}'
    print 'td.L {color: blue}'
    print 'td.M {color: blue}'
    print 'td.V {color: blue}'
    print 'td.W {color: blue}'
print '</style>'
print '</head>'
print '<body>'
print '<h1>GLAM2: Gapped Local Alignment of Motifs</h1>'
print '<p style="font-family: monospace">', version, '<br>', commandline, '</p>'
print '<p>If you use this program in your research, please cite:<b> MC Frith, NFW Saunders, TL Bailey, Discovering Sequence Motifs with Arbitrary Insertions and Deletions (not quite published yet).</b></p>'
print '<form enctype="application/x-www-form-urlencoded" method="POST" target="_new" action="@SITE_URL@/cgi-bin/process_request.cgi">'
print '<ul>'
#print '<li><a href="">Compare this motif</a> to known motifs using TOMTOM.</li>'
#print '<li><a href="">Search sequence databases with this motif</a> using GLAM2SCAN.</li>'
#print '<li><a href="">Mask this motif</a> and do another GLAM2 search.</li>'
#print '<li><a href="">Get plain-text version</a> of this result.</li>'
print '</ul>'

def alntable(aln, keypos):
    print '<table>'
    print '<tr>'
    print '<th style="padding-right: 1em">NAME</th>'
    print '<th style="padding-right: 1em">START</th>'
    print '<th style="text-align: center" colspan="', len(keypos), '">SITES</th>'
    print '<th style="padding-left: 1em">END</th>'
    print '<th style="padding-left: 1em">STRAND</th>'
    print '<th style="padding-left: 1em">MARGINAL SCORE</th>'
    print '</tr>'
    print '<tbody>'
    for row in aln:
        print '<tr>'
        print '<td style="padding-right: 1em">', row[0], '</td>'
        print '<td style="padding-right: 1em;text-align: right">', row[1], '</td>'
        for i in range(len(keypos)):
            if keypos[i] == '*':
                print '<td class="kk', row[2][i], '">', row[2][i], '</td>'
            else:
                print '<td class="jj">', row[2][i], '</td>'
        print '<td style="padding-left: 1em;text-align: right">', row[3], '</td>'
        print '<td style="padding-left: 1em;text-align: center">', row[4], '</td>'
        print '<td style="padding-left: 1em">', row[5], '</td>'
        print '</tr>'
    print '</tbody>'
    print '</table>'

def print_pspm(imotif, pspm, columns, sequences):
    print '<input type="hidden" name="pspm' + str(imotif+1) + '" value="'
    print 'letter-probability matrix: alength= ' + str(alen),
    print ' w= ' + str(columns) + ' nsites= ' + str(sequences) + ' E= 1'
    for col in pspm:
        for entry in col:
            print str(float(entry)/sequences) + ' ',
            #print entry + ' ',
        print 
    print '">'
    print '<input type="submit" name="action" value="View PSPM %d">' % (imotif+1)
    print '<br><input type="submit" name="action" value="Compare PSPM %d"><b> to known motifs in motif databases using <a href="http://meme.nbcr.net/tomtom">Tomtom</a>.</b>' % (imotif+1)

def seqlogo(name, score):
    print '<table> <tr> <td> Score: <b>', score, '</b></td>'
    print '<td><img src="' + name + '.png"></td></tr></table>'

print '<h2>Best Motif Found:</h2>'
a = alignments[0]
alntable(a[2], a[1])
seqlogo("logo1", a[0])
f = freq_matrices[0]
print_pspm(0, f[0], f[1], f[2])

print '<h2>Replicates:</h2>'
print '<p>Check that at least some of these are similar to the best motif found.  If not, there may well be an even better motif: <a href="@SITE_URL@/glam2.html">re-run GLAM2</a> with more iterations to find it.</p>'
print '<p>'
i = 1
for a in alignments[1:]:
    seqlogo("logo"+str(i), a[0])
    f = freq_matrices[i]
    print_pspm(i, f[0], f[1], f[2])
    i = i + 1
if len(alignments) < 2:
    print '<strong>No replicates were performed!</strong>'
print '</p>'

# close the HTML:
print '</form></body>'
print '</html>'
