#include <assert.h>

#include "config.h"
#include "dir.h"
#include "spamo-output.h"
#include "xml-out.h"


#define SPAMO_EPS_TEMPLATE_FILE "spamo_template.eps"
#define GHOSTSCRIPT_FLAGS " -q -dSAFER -dBATCH -dNOPAUSE -dDOINTERPOLATE -sDEVICE=png16m -dTextAlphaBits=4 -dGraphicsAlphaBits=4 -dEPSCrop -sOutputFile="

const char* xml_indicator = "<?xml version='1.0' encoding='UTF-8' standalone='yes'?>\n";

const char* spamo_dtd = 
"<!DOCTYPE spamo[\n"
"<!ELEMENT spamo (model, primary_motif, run_time)>\n"
"<!ATTLIST spamo version CDATA #REQUIRED release CDATA #REQUIRED>\n"
"<!ELEMENT model (command_line, margin, bin_size, bin_max, cutoff, host, when)>\n"
"<!ELEMENT command_line (#PCDATA)>\n"
"<!ELEMENT margin (#PCDATA)>\n"
"<!ELEMENT bin_size (#PCDATA)>\n"
"<!ELEMENT bin_max (#PCDATA)>\n"
"<!ELEMENT cutoff (#PCDATA)>\n"
"<!ELEMENT host (#PCDATA)>\n"
"<!ELEMENT when (#PCDATA)>\n"
"<!ELEMENT primary_motif (motif, secondary_motif+)>\n"
"<!ELEMENT secondary_motif (spacing+, motif, histogram, redundant?)>\n"
"<!ELEMENT spacing EMPTY>\n"
"<!ATTLIST spacing strand (same|opposite) #REQUIRED side (left|right) #REQUIRED bin CDATA #REQUIRED num CDATA #REQUIRED pvalue CDATA #REQUIRED>\n"
"<!ELEMENT histogram (same_strand, opposite_strand)>\n"
"<!ATTLIST histogram total CDATA #REQUIRED max CDATA #REQUIRED>\n"
"<!ELEMENT same_strand (left_side, right_side)>\n"
"<!ELEMENT opposite_strand (left_side, right_side)>\n"
"<!ELEMENT left_side (bin+)>\n"
"<!ELEMENT right_side (bin+)>\n"
"<!ELEMENT bin EMPTY>\n"
"<!ATTLIST bin i CDATA #REQUIRED n CDATA #REQUIRED p CDATA #REQUIRED>\n"
"<!ELEMENT redundant (secondary_motif+)>\n"
"<!-- motif contains the probability of each of the nucleotide bases at each position;\n"
"     i starts at 1; A, C, G and T are probabilities that sum to 1 -->\n"
"<!ELEMENT motif (pos+)>\n"
"<!ATTLIST motif name CDATA #REQUIRED alt CDATA #IMPLIED length CDATA #REQUIRED \n"
"  nsites CDATA #IMPLIED evalue CDATA #IMPLIED url CDATA #IMPLIED>\n"
"<!ELEMENT pos EMPTY>\n"
"<!ATTLIST pos i CDATA #REQUIRED A CDATA #REQUIRED C CDATA #REQUIRED G CDATA #REQUIRED T CDATA #REQUIRED>\n"
"<!-- run time is measured in real time and cpu time -->\n"
"<!ELEMENT run_time EMPTY>\n"
"<!ATTLIST run_time cpu CDATA #REQUIRED real CDATA #REQUIRED>\n"
"]>\n";

/**************************************************************************
 * Outputs indent multiples of tab
 * Assumes indent is non-negative
 **************************************************************************/
void output_indent(FILE *file, char *tab, int indent) {
  assert(indent >= 0);
  while (indent--) fputs(tab, file);
}

/**************************************************************************
 * Outputs xml for a motif
 **************************************************************************/
void output_motif(FILE *xml_output, MOTIF_T *motif, char *tab, int indent, char **buffer, int *buffer_len) {
  int i, len;
  char *name, *alt, *url;
  MATRIX_T *freqs;
  double A, C, G, T;

  name = get_motif_id(motif);
  alt = get_motif_id2(motif);
  len = get_motif_length(motif);
  url = get_motif_url(motif);
  freqs = get_motif_freqs(motif);

  output_indent(xml_output, tab, indent);
  fputs("<motif ", xml_output);
  fprintf(xml_output, "name=\"%s\" ", replace_xml_chars2(name, buffer, buffer_len, 0, TRUE));
  if (alt && alt[0] != '\0') fprintf(xml_output, "alt=\"%s\" ", replace_xml_chars2(alt, buffer, buffer_len, 0,  TRUE));
  fprintf(xml_output, "length=\"%d\" nsites=\"%g\" evalue=\"%g\" ", len, get_motif_nsites(motif), get_motif_evalue(motif));
  if (url && url[0] != '\0') fprintf(xml_output, "url=\"%s\"", replace_xml_chars2(url, buffer, buffer_len, 0,  TRUE));
  fprintf(xml_output, ">\n");
  for (i = 0; i < len; ++i) {
    A = get_matrix_cell(i, 0, freqs);
    C = get_matrix_cell(i, 1, freqs);
    G = get_matrix_cell(i, 2, freqs);
    T = get_matrix_cell(i, 3, freqs);
    output_indent(xml_output, tab, indent + 1);
    fprintf(xml_output, "<pos i=\"%d\" A=\"%g\" C=\"%g\" G=\"%g\" T=\"%g\"/>\n", (i+1), A, C, G, T);
  }
  output_indent(xml_output, tab, indent);
  fprintf(xml_output, "</motif>\n");
}

/**************************************************************************
 * Outputs xml for the histogram spacings for one quadrant.
 **************************************************************************/
static void output_bins(FILE *xml_output, SPACING_T *spacings, int bin_count, char *tab, int indent) {
  int i;
  for (i = 0; i < bin_count; ++i) {
    output_indent(xml_output, tab, indent);
    fprintf(xml_output, "<bin i=\"%d\" n=\"%d\" p=\"%.2g\"/>\n", i+1, spacings->bins[i], spacings->pvalues[i]);
  }
}

/**************************************************************************
 * Outputs xml for the histogram of the spacings
 **************************************************************************/
static void output_histogram(FILE *xml_output, SECONDARY_MOTIF_T *smotif, int margin, int bin, char *tab, int indent) {
  int max, possible, bin_count;
  possible = margin - get_motif_length(smotif->motif) + 1;
  bin_count = (possible / bin) + (possible % bin ? 1 : 0);
  max = smotif->max_in_one_bin;
  output_indent(xml_output, tab, indent);
  fprintf(xml_output, "<histogram total=\"%d\" max=\"%d\">\n", smotif->total_spacings, max);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<same_strand>\n");
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "<left_side>\n");
  output_bins(xml_output, smotif->spacings+(SAME | LEFT), bin_count, tab, indent + 3);
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "</left_side>\n");
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "<right_side>\n");
  output_bins(xml_output, smotif->spacings+(SAME | RIGHT), bin_count, tab, indent + 3);
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "</right_side>\n");
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "</same_strand>\n");
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<opposite_strand>\n");
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "<left_side>\n");
  output_bins(xml_output, smotif->spacings+(OPPO | LEFT), bin_count, tab, indent + 3);
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "</left_side>\n");
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "<right_side>\n");
  output_bins(xml_output, smotif->spacings+(OPPO | RIGHT), bin_count, tab, indent + 3);
  output_indent(xml_output, tab, indent + 2);
  fprintf(xml_output, "</right_side>\n");
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "</opposite_strand>\n");
  output_indent(xml_output, tab, indent);
  fprintf(xml_output, "</histogram>\n");
}

/**************************************************************************
 * Outputs xml for the histogram of the spacings
 **************************************************************************/
void output_secondary_motif(FILE *xml_output, SECONDARY_MOTIF_T *smotif, LINKLST_T *rmotifs, 
    int margin, int bin, char *tab, int indent, char **buffer, int *buffer_len) {
  LINK_T *node;
  SIGSPACE_T sig;
  int i;
  output_indent(xml_output, tab, indent);
  fprintf(xml_output, "<secondary_motif>\n");
  for (i = 0; i < smotif->sig_count; ++i) {
    sig = smotif->sigs[i];
    output_indent(xml_output, tab, indent + 1);
    fprintf(xml_output, "<spacing strand=\"%s\" side=\"%s\" bin=\"%d\" num=\"%d\" pvalue=\"%.2g\"/>\n", 
        (STRAND(sig.quad) == SAME ? "same" : "opposite" ),
        (SIDE(sig.quad) == LEFT ? "left" : "right" ), 
        sig.bin + 1, smotif->spacings[sig.quad].bins[sig.bin], sig.pvalue);
  }
  output_motif(xml_output, smotif->motif, tab, indent + 1, buffer, buffer_len);
  output_histogram(xml_output, smotif, margin, bin, tab, indent + 1);
  if (rmotifs != NULL && linklst_size(rmotifs) > 0) {
    output_indent(xml_output, tab, indent + 1);
    fputs("<redundant>\n", xml_output);
    for (node = linklst_first(rmotifs); node != NULL; node = linklst_next(node)) {
      output_secondary_motif(xml_output, (SECONDARY_MOTIF_T*)linklst_get(node), NULL, margin, bin, tab, indent + 2, buffer, buffer_len);
    }
    output_indent(xml_output, tab, indent + 1);
    fputs("</redundant>\n", xml_output);
  }
  output_indent(xml_output, tab, indent);
  fprintf(xml_output, "</secondary_motif>\n");
}

/**************************************************************************
 * Outputs an encapsulated postscript histogram representing the spacings 
 * of the secondary motif to the primary.
 **************************************************************************/
static BOOLEAN_T output_eps(FILE *file, int margin, int binsize, int binmax, double sigthresh, FILE *template, SECONDARY_MOTIF_T *smotif) {
  char *title;
  int ch, len, sequences, opts, count, i;
  SPACING_T *spacing;
  //copy the template to the destination file
  rewind(template);
  while (1) {
    if ((ch = fgetc(template)) == EOF) {
      if (ferror(template)) return FALSE;
      break;
    }
    if (fputc(ch, file) == EOF) return FALSE;
  }
  title = "";
  len = get_motif_length(smotif->motif);
  opts = margin - len + 1;
  count = (opts / binsize) + (opts % binsize ? 1 : 0);
  sequences = smotif->total_spacings;

  //write out the graph data
  if (
    fprintf(file, 
        "\n\n%% Input Data\n"
        "(%s) title\n"
        "%d margin\n"
        "%d motif-length\n"
        "%d bin-size\n"
        "%d bin-max\n"
        "%d sequences\n"
        "%g threshold\n",
        title, margin, len, binsize, binmax, sequences, sigthresh) < 0
   ) return FALSE;

  spacing = &(smotif->spacings[SAME | LEFT]);
  if (fputs("\n\n% Same Left\n", file) == EOF) return FALSE;
  for (i = 0; i < count; ++i) {
    if (fprintf(file, "%d %g\n", spacing->bins[i], spacing->pvalues[i]) < 0) return FALSE;
  }
  spacing = &(smotif->spacings[SAME | RIGHT]);
  if (fputs("\n\n% Same Right\n", file) == EOF) return FALSE;
  for (i = 0; i < count; ++i) {
    if (fprintf(file, "%d %g\n", spacing->bins[i], spacing->pvalues[i]) < 0) return FALSE;
  }
  spacing = &(smotif->spacings[OPPO | LEFT]);
  if (fputs("\n\n% Opposite Left\n", file) == EOF) return FALSE;
  for (i = 0; i < count; ++i) {
    if (fprintf(file, "%d %g\n", spacing->bins[i], spacing->pvalues[i]) < 0) return FALSE;
  }
  spacing = &(smotif->spacings[OPPO | RIGHT]);
  if (fputs("\n\n% Opposite Right\n", file) == EOF) return FALSE;
  for (i = 0; i < count; ++i) {
    if (fprintf(file, "%d %g\n", spacing->bins[i], spacing->pvalues[i]) < 0) return FALSE;
  }
  if (fputs("\n\ngraph\nshowpage", file) == EOF) return FALSE;
  return TRUE;
}

/**************************************************************************
 * Makes the histogram file name from the details in the motifs and the
 * file extension.
 * Caller is responsible for freeing memory
 **************************************************************************/
static char* make_hist_file_name(char *ext, MOTIF_T* primary, SECONDARY_MOTIF_T *secondary) {
  const char *fmt = "hist_%s_%s.%s";
  char dummy[1];
  char *ret;
  int len;
  len = snprintf(dummy, 1, fmt, get_motif_id(primary), get_motif_id(secondary->motif), ext);
  ret = mm_malloc(sizeof(char) * (len+1));
  snprintf(ret, (len+1), fmt, get_motif_id(primary), get_motif_id(secondary->motif), ext);
  return ret;
}

/**************************************************************************
 * Makes the Ghostscript command to convert the passed eps file into
 * the passed png file.
 * Caller is responsible for freeing memory
 **************************************************************************/
static char* make_gs_command(char *eps_file, char *png_file) {
  const char *fmt = GHOSTSCRIPT_PATH GHOSTSCRIPT_FLAGS "%s %s"; //GHOSTSCRIPT_PATH is defined in config.h
  char dummy[1];
  char *ret;
  int len;
  len = snprintf(dummy, 1, fmt, png_file, eps_file);
  ret = mm_malloc(sizeof(char) * (len+1));
  snprintf(ret, (len+1), fmt, png_file, eps_file);
  return ret;
}

/**************************************************************************
 * Creates a Portable Network Graphic histogram
 * Warning, does not check for existance of ghostscript, 
 * call file_executable(GHOSTSCRIPT_PATH) before attempting.
 **************************************************************************/
static void create_png
(int margin, int binsize, int binmax, double sigthresh, char *dir, FILE *template, MOTIF_T* primary, SECONDARY_MOTIF_T *secondary) 
{
  char *command, *png_name, *png_path;
  FILE *pipe;
  png_name = make_hist_file_name("png", primary, secondary);
  png_path = make_path_to_file(dir, png_name);
  command = make_gs_command("-", png_path);
  pipe = popen(command, "w");
  if (pipe) {
    output_eps(pipe, margin, binsize, binmax, sigthresh, template, secondary);
    (void)pclose(pipe); //ignore problems...
  }
  free(command);
  free(png_path);
  free(png_name);
}

/**************************************************************************
 * Creates a Encapsulated Postscript histogram
 **************************************************************************/
static void create_eps
(int margin, int binsize, int binmax, double sigthresh, char *dir, FILE *template, MOTIF_T* primary, SECONDARY_MOTIF_T *secondary) 
{
  char *eps_name, *eps_path;
  FILE *file;
  eps_name = make_hist_file_name("eps", primary, secondary);
  eps_path = make_path_to_file(dir, eps_name);
  file = fopen(eps_path, "w");
  output_eps(file, margin, binsize, binmax, sigthresh, template, secondary);
  fclose(file);
  free(eps_path);
  free(eps_name);
}


/**************************************************************************
 * Creates both EPS and PNG histograms
 * Warning, does not check for existance of ghostscript, 
 * call file_executable(GHOSTSCRIPT_PATH) before attempting.
 **************************************************************************/
static void create_eps_and_png
(int margin, int binsize, int binmax, double sigthresh, char *dir, FILE *template, MOTIF_T* primary, SECONDARY_MOTIF_T *secondary)
{
  char *command, *eps_name, *eps_path, *png_name, *png_path;
  FILE *file;
  int ret;
  eps_name = make_hist_file_name("eps", primary, secondary);
  eps_path = make_path_to_file(dir, eps_name);
  file = fopen(eps_path, "w");
  output_eps(file, margin, binsize, binmax, sigthresh, template, secondary);
  fclose(file);
  png_name = make_hist_file_name("png", primary, secondary);
  png_path = make_path_to_file(dir, png_name);
  command = make_gs_command(eps_path, png_path);
  (void)system(command); //ignore problems...
  free(command);
  free(png_path);
  free(png_name);
  free(eps_path);
  free(eps_name);
}

/**************************************************************************
 * Creates histograms
 **************************************************************************/
void create_histograms
(int margin, int binsize, int binmax, double sigthresh, char *dir, 
 MOTIF_T *primary_motif, LINKLST_T *secondary_motifs, 
 BOOLEAN_T make_eps, BOOLEAN_T make_png) 
{
  void (*create_histogram)(int, int, int, double, char*, FILE*, MOTIF_T*, SECONDARY_MOTIF_T*);
  char *template_path;
  FILE *template;
  LINK_T *node;
  GROUPED_MOTIF_T *gmotif;
  //check that we can convert eps to png (if png wanted)
  if (make_png && !file_executable(GHOSTSCRIPT_PATH)) {
    make_png = FALSE; //can't create a png without the ghostscript program
  }
  //check that histograms are actually wanted
  if (!(make_eps || make_png)) return;
  //check that we have access to the template, otherwise we can't create any histograms
  template_path = make_path_to_file(ETC_DIR, SPAMO_EPS_TEMPLATE_FILE);
  if (!file_exists(template_path)) {
    free(template_path);
    return;
  }
  //choose the function for making the histogram
  if (make_eps && make_png) {
    create_histogram = create_eps_and_png;
  } else if (make_eps) {
    create_histogram = create_eps;
  } else if (make_png) {
    create_histogram = create_png;
  }

  //open the template
  template = fopen(template_path, "r");
  //loop over the non-redundant significant motifs and make histograms
  for (node = linklst_first(secondary_motifs); node != NULL; node = linklst_next(node)) {
    gmotif = (GROUPED_MOTIF_T*)linklst_get(node);
    create_histogram(margin, binsize, binmax, sigthresh, dir, template, primary_motif, gmotif->best);
  }
  fclose(template);
  free(template_path);
}


/**************************************************************************
 * Dump sequence matches
 *
 * Outputs the sequences with the primary and secondary motif match in 
 * uppercase. Does not order the sequence but instead provides a second
 * column with the secondary position offset to use with the sort program.
 *
 * Sort individual output:
 *  sort -n -k 2,2 -o seqs_primary_secondary.txt seqs_primary_secondary.txt
 * Or sort all outputs:
 *  for f in seqs_*.txt; do sort -n -k 2,2 -o $f $f; done
 *
 **************************************************************************/
void dump_sequence_matches(FILE *out, int margin, RBTREE_T *sequences, MOTIF_T *primary_motif, SECONDARY_MOTIF_T *secondary_motif, int *matches) {
  RBNODE_T *node;
  SEQUENCE_T *sequence;
  int seqlen, i, start, end, secondary, secondary_pos;
  BOOLEAN_T primary_rc, secondary_rc; 
  char *buffer, *seq;
  seqlen = margin * 2 + get_motif_length(primary_motif);
  buffer = (char*)mm_malloc(sizeof(char) * (seqlen + 1));
  for (node = rbtree_first(sequences); node != NULL; node = rbtree_next(node)) {
    sequence = (SEQUENCE_T*)rbtree_value(node);
    primary_rc = sequence->primary_match < 0;
    secondary = matches[sequence->index];
    if (secondary == 0) continue;
    secondary_rc = secondary < 0;
    secondary_pos = (secondary_rc ? -secondary : secondary);
    seq = sequence->data;
    for (i = 0; i < seqlen; ++i) {
      buffer[i] = tolower(seq[i]);
    }
    buffer[seqlen] = '\0';
    // uppercase primary
    start = margin;
    end = margin + get_motif_length(primary_motif);
    for (i = start; i < end; ++i) {
      buffer[i] = toupper(buffer[i]);
    }
    // uppercase secondary
    // note orign was one, subtract 1 to make origin zero as required for arrays
    start = secondary_pos -1;
    end = start + get_motif_length(secondary_motif->motif);
    for (i = start; i < end; ++i) {
      buffer[i] = toupper(buffer[i]);
    }
    //output line to file
    fprintf(out, "%s    %d    %s    %s\n", buffer, secondary_pos, (secondary_rc == primary_rc ? "s" : "o"), sequence->name);
  }
}

/**************************************************************************
 * Output sequence matches
 *
 * Create an output file and dump the sequences to file.
 *
 * Sort individual output:
 *  sort -n -k 2,2 -o seqs_primary_secondary.txt seqs_primary_secondary.txt
 * Or sort all outputs:
 *  for f in seqs_*.txt; do sort -n -k 2,2 -o $f $f; done
 *
 **************************************************************************/
void output_sequence_matches(char *dir, int margin, RBTREE_T *sequences, MOTIF_T *primary_motif, SECONDARY_MOTIF_T *secondary_motif, int *matches) {
  FILE *out;
  int file_name_len;
  char *file_path, *file_name;
  char *file_pattern = "seqs_%s_%s.txt";
  file_name_len = strlen(get_motif_id(primary_motif)) + strlen(get_motif_id(secondary_motif->motif)) + strlen(file_pattern) + 1;
  file_name = mm_malloc(sizeof(char) * file_name_len);
  snprintf(file_name, file_name_len, file_pattern, get_motif_id(primary_motif), get_motif_id(secondary_motif->motif));
  file_path = make_path_to_file(dir, file_name);
  out = fopen(file_path, "w");
  dump_sequence_matches(out, margin, sequences, primary_motif, secondary_motif, matches);
  fclose(out);
  free(file_path);
  free(file_name);
}

