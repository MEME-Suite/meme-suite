package MemeSAX;

use base 'CheckingSAX';

use strict;
use warnings;

use CheckingSAX;
use Alphabet;

my $any_re = qr/^(.*)$/;
my $sci_re = qr/[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?/;
my $sci_or_inf_re = qr/(?:$sci_re|inf)/;
my $num_re = qr/^([+-]?$sci_or_inf_re)$/;
my $num_trim_re = qr/^\s*([+-]?$sci_or_inf_re)\s*$/;
my $pos_num_re = qr/^([+]?$sci_or_inf_re)$/;
my $pos_num_trim_re = qr/^\s*([+]?$sci_or_inf_re)\s*$/;
my $int_re = qr/^(\d+)$/;
my $int_trim_re = qr/^\s*(\d+)\s*$/;
my $float_re = qr/^(\d+(?:\.\d+)?)$/;
my $float_trim_re = qr/^\s*(\d+(?:\.\d+)?)\s*$/;
my $trim_re = qr/^\s*(.*?)\s*$/;
my $text_re = qr/^(.*\S.*)$/;
my $nospace_re = qr/^(\S+)$/;
my $sym_re = qr/[A-Za-z0-9\.\*\-]/;
my $sym_id_re = qr/^([a-zA-Z]|n[0-9]|x[a-zA-Z0-9]{2})$/;

my $ST_IN_SITE = [{ELE => 'letter_ref', RPT => $RPT_ALO, ATRS => [
      {ATR => 'letter_id', VAL => $sym_id_re}]}];
my $ST_IN_CSITE = [
  {ELE => 'left_flank', VAL => qr/^\s*($sym_re*)\s*$/},
  {ELE => 'site', TO => $ST_IN_SITE},
  {ELE => 'right_flank', VAL => qr/^\s*($sym_re*)\s*$/}];
my $ST_IN_SCORES = [
  {ELE => 'alphabet_matrix', NAME => 'sc_alphabet_matrix', TO => [
      {ELE => 'alphabet_array', NAME => 'sc_am_alphabet_array', RPT => $RPT_ALO, TO => [
          {ELE => 'value', NAME => 'sc_am_aa_value', RPT => $RPT_ALO, ATRS => [
              {ATR => 'letter_id', VAL => $sym_id_re}
            ], VAL => $num_trim_re}]}]}];
my $ST_IN_PROBS = [
  {ELE => 'alphabet_matrix', NAME => 'pr_alphabet_matrix', TO => [
      {ELE => 'alphabet_array', NAME => 'pr_am_alphabet_array', RPT => $RPT_ALO, TO => [
          {ELE => 'value', NAME => 'pr_am_aa_value', RPT => $RPT_ALO, ATRS => [
              {ATR => 'letter_id', VAL => $sym_id_re}
            ], VAL => $num_trim_re}]}]}];
my $ST_IN_CSITES = [{ELE => 'contributing_site', RPT => $RPT_ALO, TO => $ST_IN_CSITE, ATRS => [
      {ATR => 'sequence_id', VAL => $text_re},
      {ATR => 'position', VAL => $int_re},
      {ATR => 'strand', VAL => qr/^(plus|minus|none)$/},
      {ATR => 'pvalue', VAL => $pos_num_re}]}];
my $ST_IN_SSITES = [{ELE => 'scanned_site', RPT => $RPT_ANY, ATRS => [
      {ATR => 'motif_id', VAL => $text_re},
      {ATR => 'strand', VAL => qr/^(plus|minus|none)$/},
      {ATR => 'position', VAL => $int_re},
      {ATR => 'pvalue', VAL => $pos_num_re}]}];
my $ST_IN_MOTIF = [
  {ELE => 'scores', TO => $ST_IN_SCORES},
  {ELE => 'probabilities', TO => $ST_IN_PROBS},
  {ELE => 'regular_expression', RPT => $RPT_OPT, VAL => qr/^\s*((?:$sym_re|\[$sym_re+\])+)\s*$/},
  {ELE => 'contributing_sites', TO => $ST_IN_CSITES}];
my $ST_BGFREQS = [
  {ELE => 'alphabet_array', NAME => 'bf_alphabet_array', TO => [
      {ELE => 'value', NAME => 'bf_aa_value', RPT => $RPT_ALO, ATRS => [
          {ATR => 'letter_id', VAL => $sym_id_re}
        ], VAL => $num_trim_re}]}];
my $ST_IN_LFREQS = [
  {ELE => 'alphabet_array', NAME => 'lf_alphabet_array', TO => [
      {ELE => 'value', NAME => 'lf_aa_value', RPT => $RPT_ALO, ATRS => [
          {ATR => 'letter_id', VAL => $sym_id_re}
        ], VAL => $num_trim_re}]}];
my $ST_IN_ALPHABET = [{ELE => 'letter', NAME => 'alphabet_letter', RPT => $RPT_ALO, ATRS => [
      {ATR => 'id', VAL => $text_re},
      {ATR => 'symbol', VAL => qr/^($sym_re)$/},
      {ATR => 'aliases', OPT => qr/^($sym_re+)$/},
      {ATR => 'complement', OPT => qr/^($sym_re)$/},
      {ATR => 'equals', OPT => qr/^($sym_re*)$/},
      {ATR => 'name', OPT => $text_re},
      {ATR => 'colour', OPT => \&_value_colour},
    ]}];
my $ST_IN_SSS = [{ELE => 'scanned_sites', RPT => $RPT_ALO, TO => $ST_IN_SSITES, ATRS => [
      {ATR => 'sequence_id', VAL => $text_re},
      {ATR => 'pvalue', VAL => $num_re},
      {ATR => 'num_sites', VAL => $int_re}]}];
my $ST_IN_MOTIFS = [{ELE => 'motif', RPT => $RPT_ANY, TO => $ST_IN_MOTIF, ATRS =>[
      {ATR => 'id', VAL => $text_re},
      {ATR => 'name', VAL => $text_re},
      {ATR => 'width', VAL => $int_re},
      {ATR => 'sites', VAL => $int_re},
      {ATR => 'llr', VAL => $num_re},
      {ATR => 'ic', VAL => $num_re},
      {ATR => 're', VAL => $num_re},
      {ATR => 'bayes_threshold', VAL => $num_re},
      {ATR => 'e_value', VAL => $num_re},
      {ATR => 'elapsed_time', VAL => $num_re},
      {ATR => 'url', OPT => qr/^(\S*)$/}
    ]}];
my $ST_IN_MODEL = [
  {ELE => 'command_line', VAL => $trim_re},
  {ELE => 'host', VAL => $trim_re},
  {ELE => 'type', VAL => \&_value_modtype},
  {ELE => 'nmotifs', VAL => $int_trim_re},
  {ELE => 'evalue_threshold', VAL => $pos_num_trim_re},
  {ELE => 'object_function', VAL => $trim_re}, #TODO stricter RE
  {ELE => 'min_width', VAL => $int_trim_re},
  {ELE => 'max_width', VAL => $int_trim_re},
  # These optional values were in Tim's experimental "new" MEME branch...
  {ELE => 'mask_type', RPT => $RPT_OPT, VAL => $any_re},
  {ELE => 'min_key', RPT => $RPT_OPT, VAL => $any_re},
  {ELE => 'max_key', RPT => $RPT_OPT, VAL => $any_re},
  {ELE => 'negfile', RPT => $RPT_OPT, VAL => $any_re},
  {ELE => 'kmer', RPT => $RPT_OPT, VAL => $any_re},
  {ELE => 'ncopies', RPT => $RPT_OPT, VAL => $any_re},
  # End of "new" (currently unused) values
  {ELE => 'wg', RPT => $RPT_OPT, VAL => $num_trim_re},
  {ELE => 'ws', RPT => $RPT_OPT, VAL => $num_trim_re},
  {ELE => 'endgaps', RPT => $RPT_OPT, VAL => \&_value_yesno},
  {ELE => 'substring', VAL => \&_value_yesno},
  {ELE => 'minsites', VAL => $int_trim_re},
  {ELE => 'maxsites', VAL => $int_trim_re},
  {ELE => 'wnsites', VAL => $num_trim_re},
  {ELE => 'spmap', VAL => qr/^\s*(pam|uni)\s*$/},
  {ELE => 'spfuzz', VAL => $num_trim_re},
  {ELE => 'prior', VAL => qr/^\s*(addone|dirichlet|dmix|megadmix|megap)\s*$/},
  {ELE => 'beta', VAL => $num_trim_re},
  {ELE => 'maxiter', VAL => $int_trim_re},
  {ELE => 'distance', VAL => $num_trim_re},
  {ELE => 'num_sequences', VAL => $int_trim_re},
  {ELE => 'num_positions', VAL => $int_trim_re},
  {ELE => 'seed', VAL => qr/^\s*(\-?\d+)\s*$/},
  {ELE => 'seqfrac', VAL => $num_trim_re},
  {ELE => 'strands', VAL => qr/^\s*(both|forward|none)\s*$/},
  {ELE => 'priors_file', VAL => $trim_re},
  {ELE => 'reason_for_stopping', VAL => $trim_re},
  {ELE => 'background_frequencies', TO => $ST_BGFREQS, 
    ATRS => [{ATR => 'source', VAL => $text_re}]}];
my $ST_IN_TRSET = [ # training set
  {ELE => 'alphabet', TO => $ST_IN_ALPHABET, ATRS => [
      {ATR => 'id', OPT => qr/^(nucleotide|amino-acid)$/},
      {ATR => 'length', OPT => $int_re},
      {ATR => 'name', OPT => $text_re}
    ], START => \&_start_ele_alphabet},
  {ELE => 'sequence', RPT => $RPT_ALO, ATRS => [
      {ATR => 'id', VAL => $text_re},
      {ATR => 'name', VAL => $text_re},
      {ATR => 'length', VAL => $int_re},
      {ATR => 'weight', VAL => $pos_num_re}]},
  {ELE => 'letter_frequencies', TO => $ST_IN_LFREQS}];
my $ST_IN_MEME = [
  {ELE => 'training_set', TO => $ST_IN_TRSET, ATRS => [
      {ATR => 'datafile', VAL => $text_re},
      {ATR => 'length', VAL => $int_re}]},
  {ELE => 'model', TO => $ST_IN_MODEL},
  {ELE => 'motifs', TO => $ST_IN_MOTIFS},
  {ELE => 'scanned_sites_summary', RPT => $RPT_OPT, TO => $ST_IN_SSS, ATRS => [
      {ATR => 'p_thresh', VAL => $num_re}]}];
my $ST_START = [
  {ELE => 'MEME', NAME => 'meme', RPT => $RPT_ONE, TO => $ST_IN_MEME, ATRS => [
      {ATR => 'version', VAL => qr/^(\d+\.\d+\.\d+)$/},
      {ATR => 'release', VAL => $text_re}
    ], START => \&_start_ele_meme}];

#
# Return the defininition of a MEME XML file.
#
sub _xml_def {
  return $ST_START;
}

#
# Split the version into the three numbers
# Keep the release attribute unmodified.
#
sub _start_ele_meme {
  my ($self, $version, $release, %attrs) = @_;
  my ($vmajor, $vminor, $vpatch) = split('.', $version);
  return ($vmajor, $vminor, $vpatch, $release);
}

#
# Merge the optional 'id' and 'length' attributes into a single 'type' attribute.
# Keep the name attribute unmodified.
#
sub _start_ele_alphabet {
  my ($state, $id, $length, $name) = @_;
  my $type;
  if (defined($id)) {
    if ($id eq 'nucleotide') {
      $type = 'dna';
      if (defined($length)) {
        $state->_error("Expected length of builtin DNA alphabet to be 4.") unless ($length == 4);
      }
    } else {
      $type = 'protein';
      if (defined($length)) {
        $state->_error("Expected length of builtin protein alphabet to be 20.") unless ($length == 20);
      }
    }
  } else {
    $type = 'custom';
    if (defined($length)) {
      $state->_error("Expected length of alphabet to larger than 1.") unless ($length > 1);
    }
  }
  return ($type, $name);
}

#
# Check value is either anr, oops, tcm or zoops.
# If anr is specified then convert it to tcm before returning.
#
sub _value_modtype {
  my ($self, $value) = @_;
  if ($value =~ qr/^\s*(anr|oops|tcm|zoops)\s*$/) {
    my $type = $1;
    $type = 'tcm' if ($type eq 'anr');
    return $type;
  }
  die("expected anr, oops, tcm or zoops\n");
}

#
# Check value is either yes or no.
# Convert yes to boolean true (1) and no to boolean false (0) before returning.
#
sub _value_yesno {
  my ($self, $value) = @_;
  if ($value eq 'yes') {
    return 1;
  } elsif ($value eq 'no') {
    return 0;
  }
  die("expected yes or no\n");
}

#
# Check value is a hexadecimal number with exactly 6 digits.
# Convert into a decimal number before returning.
#
sub _value_colour {
  my ($self, $value) = @_;
  return hex($value) if ($value =~ m/^[0-9A-Fa-f]{6}$/);
  die("expected hexadecimal colour value\n");
}
