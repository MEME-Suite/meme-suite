package MemeSAX;

use strict;
use warnings;

require Exporter;
our @ISA = qw(Exporter);
our @EXPORT_OK = qw();

use XML::Parser::Expat;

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

my $RPT_ONE = 0; # occur once only (default)
my $RPT_OPT = 1; # optionally occur once
my $RPT_ALO = 2; # repeat one or more times
my $RPT_ANY = 3; # repeat any number of times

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
my $ST_IN_ALPHABET = [{ELE => 'letter', NAME => 'alphabet_letter', RPT => $RPT_ALO, START => \&_start_ele_alphabet_letter}];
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
  {ELE => 'type', VAL => qr/^\s*(anr|oops|tcm|zoops)\s*$/, END => \&_end_ele_type}, # END fn converts anr to tcm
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
  {ELE => 'endgaps', RPT => $RPT_OPT, VAL => qr/^\s*(no|yes)\s*$/, END => \&_end_ele_endgaps}, # END fn converts yes/no into 1/0
  {ELE => 'substring', VAL => qr/^\s*(no|yes)\s*$/, END => \&_end_ele_substring}, # END fn converts yes/no into 1/0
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
  {ELE => 'alphabet', TO => $ST_IN_ALPHABET, START => \&_start_ele_alphabet},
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
  {ELE => 'MEME', RPT => $RPT_ONE, TO => $ST_IN_MEME, START => \&_start_ele_meme}];

sub new {
  my $classname = shift;
  my $self = {};
  bless($self, $classname);
  $self->_init(@_);
  return $self;
}

#
# Callbacks are
# start_meme
# end_meme
# start_training_set
# end_training_set
# start_alphabet
# end_alphabet
# handle_alphabet_letter
# start_ambigs
# end_ambigs
# handle_ambigs_letter
# handle_sequence
# start_letter_frequencies
# end_letter_frequencies
# start_lf_alphabet_array
# end_lf_alphabet_array
# handle_lf_aa_value
# start_model
# end_model
# handle_command_line
# handle_host
# handle_type
# handle_nmotifs
# handle_evalue_threshold
# handle_object_function
# handle_min_width
# handle_max_width
# handle_wg
# handle_ws
# handle_endgaps
# handle_substring
# handle_minsites
# handle_maxsites
# handle_wnsites
# handle_spmap
# handle_spfuzz
# handle_prior
# handle_beta
# handle_maxiter
# handle_distance
# handle_num_sequences
# handle_num_positions
# handle_seed
# handle_seqfrac
# handle_strands
# handle_priors_file
# handle_reason_for_stopping
# start_background_frequencies
# end_background_frequencies
# start_bf_alphabet_array
# end_bf_alphabet_array
# handle_bf_aa_value
# start_motifs
# end_motifs
# start_motif
# end_motif
# start_scores
# end_scores
# start_sc_alphabet_matrix
# end_sc_alphabet_matrix
# start_sc_am_alphabet_array
# end_sc_am_alphabet_array
# handle_sc_am_aa_value
# start_probabilities
# end_probabilities
# start_pr_alphabet_matrix
# end_pr_alphabet_matrix
# start_pr_am_alphabet_array
# end_pr_am_alphabet_array
# handle_pr_am_aa_value
# handle_regular_expression
# start_contributing_site
# end_contributing_site
# handle_left_flank
# start_site
# end_site
# handle_letter_ref
# handle_right_flank
# start_scanned_sites_summary
# end_scanned_sites_summary
# start_scanned_sites
# end_scanned_sites
# handle_scanned_site
# 
#
#
#
#
sub setHandlers {
  my $self = shift;
  my %handlers = @_;
  my ($key, $value);
  while (($key, $value) = each(%handlers)) {
    $self->{handlers}->{$key} = $value;
  }
}

sub parse_more {
  my $self = shift;
  my ($buffer) = @_;
  if (@{$self->{errors}}) {
    die("Unable to parse more as there are unhandled errors:\n" . join("\n", @{$self->{errors}}));
  }
  $self->{parser}->parse_more($buffer);
}

sub parse_done {
  my $self = shift;
  if (@{$self->{errors}}) {
    die("Unable to finish parsing as there are unhandled errors:\n" . join("\n", @{$self->{errors}}));
  }
  $self->{parser}->parse_done();
}

sub has_errors {
  my $self = shift;
  return scalar(@{$self->{errors}});
}

sub get_errors {
  my $self = shift;
  return @{$self->{errors}};
}

sub _init {
  my $self = shift;
  my ($userdata, %handlers) = @_;

  my $parser = new XML::Parser::ExpatNB; # non blocking parser
  $parser->setHandlers(Start => sub {$self->_handle_start(@_);});
  $parser->setHandlers(End => sub {$self->_handle_end(@_);});
  $parser->setHandlers(Char => sub {$self->_handle_char(@_);});
  $self->{parser} = $parser;
  $self->{userdata} = $userdata;
  $self->{handlers} = {};
  $self->{expected} = [];
  $self->{errors} = [];
  $self->{text} = undef;
  $self->_expand($ST_START);
  &setHandlers($self, %handlers);
}

sub _expand {
  my $self = shift;
  my ($state) = @_;
  my @substates = @{$state};
  for (my $i = scalar(@substates) - 1; $i >= 0; $i--) {
    my $expect = {%{$substates[$i]}, SEEN => 0};
    $expect->{RPT} = 0 unless(defined($expect->{RPT}));
    push(@{$self->{expected}}, $expect);
  }
}

sub _find {
  my $self = shift;
  my ($element) = @_;
  my $top;
  # make sure the element is expected
  while (1) {
    $top = ${$self->{expected}}[-1];
    die("Unexpected element " . $element . "\n") unless (defined($top));
    # break out of loop if we've found the element
    last if ($top->{ELE} eq $element);
    # make sure this element can be discarded
    unless ($top->{SEEN} > 0 || $top->{RPT} == $RPT_OPT || $top->{RPT} == $RPT_ANY) {
      die("Missing element " . $top->{ELE} . "\n"); 
    }
    pop(@{$self->{expected}});
  }
  return $top;
}

sub _handle_start {
  my $self = shift;
  my ($expat, $element, @attr_pairs) = @_;

  my $top = $self->_find($element);
  # check that we can have more of this element
  unless ($top->{SEEN} == 0 || $top->{RPT} == $RPT_ALO || $top->{RPT} == $RPT_ANY) {
    die("Too many of element " . $top->{ELE} . "\n");
  }
  # increment the sighting count
  $top->{SEEN} += 1;
  # process
  if (defined($top->{START})) {
    # the method for processing the attributes is complex or has some side effect
    # so it must be handled by a subroutine
    $top->{PARAMS} = [$top->{START}($self, @attr_pairs)];
  } else {
    my %values = @attr_pairs;
    my @expected = (defined($top->{ATRS}) ? @{$top->{ATRS}} : ());
    my @params = ();
    for (my $i = 0; $i < scalar(@expected); $i++) {
      my $expect = $expected[$i];
      my $attribute = $expect->{ATR};
      my $value = $values{$attribute};
      if (defined($value)) {
        my $pattern = (defined($expect->{VAL}) ? $expect->{VAL} : $expect->{OPT});
        if (defined($pattern)) {
          unless ($value =~ $pattern) {
            $self->_error("$element\@$attribute has invalid value \"$value\"");
          } else {
            $value = $1;
          }
        }
      } else {
        $self->_error("$element\@$attribute missing") if (defined($expect->{VAL}));
      }
      push(@params, $value);
    }
    if (defined($top->{TO})) { #has sub states so need to call 'start_'
      my $call_name = 'start_' . (defined($top->{NAME}) ? $top->{NAME} : $element);
      $self->_call($call_name, @params);
    } else { # do the callback on end prefixed with the name 'handle_'
      $top->{PARAMS} = \@params;
    }
    if (defined($top->{WATCH})) { # we need to record something from the attributes
      $top->{WATCH}($self, @params);
    }
  }
  # expand states
  $self->_expand($top->{TO}) if (defined($top->{TO}));
  if ($top->{VAL}) {
    $self->{text} = '';
  } else {
    $self->{text} = undef;
  }
}

sub _handle_end {
  my $self = shift;
  my ($expat, $element) = @_;
  my $top = $self->_find($element);
  # process
  if (defined($top->{END})) {
    $top->{END}($self, $top, @{$top->{PARAMS}});
    $self->{text} = undef;
  } else {
    my $value = $self->{text};
    $self->{text} = undef;
    if (defined($top->{VAL})) {
      unless ($value =~ $top->{VAL}) {
        $self->_error("$element has invalid value \"$value\"");
      }
      $value = $1;
    }
    my @end_param = (defined($value) ? ($value) : ());
    if (defined($top->{TO})) { #has sub states so need to call 'end_'
      my $call_name = 'end_' . (defined($top->{NAME}) ? $top->{NAME} : $element);
      $self->_call($call_name, @end_param);
    } else { # call handle
      my $call_name = 'handle_' . (defined($top->{NAME}) ? $top->{NAME} : $element);
      $self->_call($call_name, @{$top->{PARAMS}}, @end_param);
    }
    
  }
}

sub _handle_char {
  my $self = shift;
  my ($expat, $string) = @_;
  $self->{text} .= $string if defined $self->{text};
}

sub _error {
  my $self = shift;
  my ($message) = @_;
  push(@{$self->{errors}}, $message);
}

sub _valid {
  my $self = shift;
  my ($attrs, $elem, $attr, $pattern, $optional) = @_;
  my $value;
  if (defined($attrs)) {
    $value = $attrs->{$attr};
  } else {
    $value = $self->{text};
  }
  unless (defined($value)) {
    $self->_error("$elem/\@$attr missing") unless $optional;
    return undef;
  }
  if (defined($pattern)) {
    unless ($value =~ m/$pattern/) {
      $self->_error("$elem/\@$attr has invalid value \"$value\"");
      return undef;
    }
    if (wantarray) {
      return ($1, $2, $3, $4, $5, $6, $7, $8, $9);
    } else {
      return $1;
    }
  } else {
    return $value;
  }
}

sub _call {
  my $self = shift;
  my ($call, @args) = @_;
  if (defined($self->{handlers}->{$call}) &&  !$self->has_errors()) {
    $self->{handlers}->{$call}($self->{userdata}, @args);
  }
}

##############################################################################
#                           HANDLE ELEMENTS
##############################################################################

sub _start_ele_meme {
  my ($state, %attrs) = @_;
  my $release = $state->_valid(\%attrs, 'MEME', 'release');
  my ($major_ver, $minor_ver, $patch_ver) = $state->_valid(
    \%attrs, 'MEME', 'version', qr/^(\d+)(?:\.(\d+)(?:\.(\d+))?)?$/);
  $state->_call('start_meme', $major_ver, $minor_ver, $patch_ver, $release);
}

sub _start_ele_alphabet {
  my ($state, %attrs) = @_;
  my $id = $state->_valid(\%attrs, 'alphabet', 'id', qr/^(nucleotide|amino-acid)$/, 1);
  my $length = $state->_valid(\%attrs, 'alphabet', 'length', qr/^(\d+)$/, 1);
  my $name = $attrs{'name'};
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
  $state->_call('start_alphabet', $type, $name);
}

sub _start_ele_alphabet_letter {
  my ($state, %attrs) = @_;
  my $id = $state->_valid(\%attrs, 'letter', 'id');
  my $symbol = $state->_valid(\%attrs, 'letter', 'symbol', qr/^($sym_re)$/);
  my $aliases = $state->_valid(\%attrs, 'letter', 'aliases', qr/^($sym_re+)$/, 1);
  my $complement = $state->_valid(\%attrs, 'letter', 'complement', qr/^($sym_re)$/, 1);
  my $equals = $state->_valid(\%attrs, 'letter', 'equals', qr/^($sym_re*)$/, 1);
  my $name = $attrs{'name'};
  my $colour =  $state->_valid(\%attrs, 'letter', 'colour', qr/^([0-9A-Fa-f]{6})$/, 1);
  $colour = hex($colour) if (defined($colour)); # convert colour to integer
  return ($id, $symbol, $aliases, $complement, $equals, $name, $colour);
}

sub _end_ele_type {
  my ($state) = @_;
  my $type = $state->_valid(undef, 'type', 'value', qr/^\s*(anr|oops|tcm|zoops)\s*$/);
  $type = 'tcm' if ($type eq 'anr'); # convert anr to tcm
  $state->_call('handle_type', $type);
}

sub _end_ele_endgaps {
  my ($state) = @_;
  my $endgaps = $state->_valid(undef, 'endgaps', 'value', qr/^\s*(no|yes)\s*$/);
  my $allow_endgaps = ($endgaps eq 'yes'); # convert yes/no to boolean 1/0
  $state->_call('handle_endgaps', $allow_endgaps);
}

sub _end_ele_substring {
  my ($state) = @_;
  my $substring = $state->_valid(undef, 'substring', 'value', qr/^\s*(no|yes)\s*$/);
  my $allow_substring = ($substring eq 'yes'); # convert yes/no to boolean 1/0
  $state->_call('handle_substring', $allow_substring);
}


