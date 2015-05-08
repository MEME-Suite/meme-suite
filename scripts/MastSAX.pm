package MastSAX;

use strict;
use warnings;

require Exporter;
our @ISA = qw(Exporter);
our @EXPORT_OK = qw();

use Data::Dumper;
use XML::Parser::Expat;

use Alphabet;

my $any_re = qr/^(.*)$/;
my $any_multiline_re = qr/^([\S\s]*)$/;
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
my $allowed_sym_re = qr/[A-Za-z0-9\.\*\-]/;
my $sym_re = qr/^($allowed_sym_re)$/;
my $syms_re = qr/^($allowed_sym_re+)$/;
my $sym_id_re = qr/^([a-zA-Z]|n[0-9]|x[a-zA-Z0-9]{2})$/;

my $RPT_ONE = 0; # occur once only (default)
my $RPT_OPT = 1; # optionaly occur once
my $RPT_ALO = 2; # repeat one or more times
my $RPT_ANY = 3; # repeat any number of times

my $ST_IN_SEG = [
  {ELE => 'data', VAL => \&_sequence_seq},
  {ELE => 'hit', RPT => $RPT_ALO, ATRS => [
      {ATR => 'pos', VAL => $int_re},
      {ATR => 'idx', VAL => $int_re},
      {ATR => 'rc', OPT => \&_yn},
      {ATR => 'pvalue', VAL => \&_pvalue},
      {ATR => 'match', VAL => qr/^([\+ ]+)$/},
      {ATR => 'translation', OPT => \&_motif_seq}
    ]}
];

my $ST_IN_SEQUENCE = [
  # score appears once normaly and twice when strands are scanned separately
  {ELE => 'score', RPT => $RPT_ALO, ATRS => [
      {ATR => 'strand', VAL => qr/^(both|forward|reverse)$/},
      {ATR => 'combined_pvalue', VAL => \&_pvalue},
      {ATR => 'evalue', VAL => \&_evalue},
      {ATR => 'frame', OPT => qr/^([a-z])$/}
    ]},
  {ELE => 'seg', RPT => $RPT_ANY, TO => $ST_IN_SEG, ATRS => [
      {ATR => 'start', VAL => $int_re}
    ]}
];

my $ST_IN_MOTIFS = [
  {ELE => 'motif', RPT => $RPT_ANY, SILENT => 1,
    START => \&_start_ele_motif, END => \&_end_ele_motif, ATRS => [
      {ATR => 'db', VAL => $int_re},
      {ATR => 'id', VAL => $nospace_re},
      {ATR => 'alt', OPT => $nospace_re},
      {ATR => 'length', VAL => $int_re},
      {ATR => 'nsites', OPT => $int_re},
      {ATR => 'evalue', OPT => $num_re},
      {ATR => 'bad', OPT => \&_yn},
      {ATR => 'url', OPT => $nospace_re}],
    TO => [
      {ELE => 'pos', RPT => $RPT_ALO, SILENT => 1, START => \&_start_ele_pos}, 
    ]}
];

my $ST_IN_ALPHABET = [
  {ELE => 'letter', RPT => $RPT_ALO, START => \&_alphabet_letter, SILENT => 1, ATRS => [
      {ATR => 'id', VAL => $sym_id_re},
      {ATR => 'symbol', VAL => $sym_re},
      {ATR => 'aliases', OPT => $syms_re},
      {ATR => 'complement', OPT => $sym_re},
      {ATR => 'equals', OPT => $syms_re},
      {ATR => 'name', OPT => $text_re},
      {ATR => 'colour', OPT => qr/^([0-9A-F]{6})$/}
    ]}
];

my $ST_IN_SEQUENCE_ALPHABET = [
  {ELE => 'letter', NAME => 'sequence_letter', RPT => $RPT_ALO, START => \&_sequence_alphabet_letter, SILENT => 1, ATRS => [
      {ATR => 'id', VAL => $sym_id_re},
      {ATR => 'symbol', VAL => $sym_re},
      {ATR => 'aliases', OPT => $syms_re},
      {ATR => 'complement', OPT => $sym_re},
      {ATR => 'equals', OPT => $syms_re},
      {ATR => 'name', OPT => $text_re},
      {ATR => 'colour', OPT => qr/^([0-9A-F]{6})$/}
    ]}
];

my $ST_IN_CMD = [
  {ELE => 'arg', RPT => $RPT_ALO, VAL => $any_multiline_re, SILENT => 1, END => \&_handle_command_line_arg}
];

my $ST_IN_MAST = [
  {ELE => 'command_line', TO => $ST_IN_CMD, SILENT => 1, START => \&_start_command_line, END => \&_end_command_line},
  {ELE => 'settings', ATRS => [
      {ATR => 'strand_handling', VAL => qr/(combine|separate|norc|unstranded)/},
      {ATR => 'max_correlation', VAL => $num_trim_re},
      {ATR => 'remove_correlated', VAL => \&_yn},
      {ATR => 'max_seq_evalue', VAL => \&_evalue},
      {ATR => 'adjust_hit', VAL => \&_yn},
      {ATR => 'max_hit_pvalue', VAL => \&_pvalue},
      {ATR => 'max_weak_pvalue', VAL => \&_pvalue}
    ]},
  {ELE => 'alphabet', TO => $ST_IN_ALPHABET, START => \&_start_alphabet, END => \&_end_alphabet, SILENT => 1, ATRS => [
      {ATR => 'name', VAL => $text_re}]},
  {ELE => 'sequence_alphabet', RPT => $RPT_OPT, TO => $ST_IN_SEQUENCE_ALPHABET, START => \&_start_sequence_alphabet, END => \&_end_sequence_alphabet, SILENT => 1, ATRS => [
      {ATR => 'name', VAL => $text_re}]},
  {ELE => 'translate', RPT => $RPT_OPT, ATRS => [
      {ATR => 'num_sequence', VAL => $int_re},
      {ATR => 'num_motif', VAL => $int_re}
    ]},
  {ELE => 'background', START => \&_handle_ele_background},
  {ELE => 'motif_dbs', TO => [
    {ELE => 'motif_db', RPT => $RPT_ALO, SILENT => 1, END => \&_end_ele_motif_db, ATRS => [
        {ATR => 'source', VAL => $text_re},
        {ATR => 'name', OPT => $text_re},
        {ATR => 'last_mod_date', VAL => $text_re}
      ], TO => [
        {ELE => 'background', SILENT => 1, START => \&_handle_ele_motif_db_background},
      ]}
    ]},
  {ELE => 'motifs', TO => $ST_IN_MOTIFS},
  {ELE => 'correlations', TO => [
    {ELE => 'correlation', RPT => $RPT_ANY, ATRS => [
        {ATR => 'idx_a', VAL => $int_re},
        {ATR => 'idx_b', VAL => $int_re},
        {ATR => 'value', VAL => $num_re}
      ]},
    ]},
  {ELE => 'nos', RPT => $RPT_OPT, TO => [
    {ELE => 'expect', RPT => $RPT_ALO, ATRS => [
        {ATR => 'gap', OPT => $int_re},
        {ATR => 'idx', VAL => $int_re}
      ]}
    ]},
  {ELE => 'sequence_dbs', TO => [
    {ELE => 'sequence_db', RPT => $RPT_ALO, ATRS => [
        {ATR => 'source', VAL => $text_re},
        {ATR => 'name', OPT => $text_re},
        {ATR => 'last_mod_date', VAL => $text_re},
        {ATR => 'seq_count', VAL => $int_re},
        {ATR => 'residue_count', VAL => $int_re}
      ]}
    ]},
  {ELE => 'sequences', TO => [
    {ELE => 'sequence', RPT => $RPT_ANY, TO => $ST_IN_SEQUENCE, ATRS => [
        {ATR => 'db', VAL => $int_re},
        {ATR => 'name', VAL => $text_re},
        {ATR => 'comment', VAL => $any_re},
        {ATR => 'length', VAL => $int_re}
      ]}
    ]},
  {ELE => 'runtime', ATRS => [
      {ATR => 'host', VAL => $text_re},
      {ATR => 'when', VAL => $text_re},
      {ATR => 'cycles', VAL => $int_re},
      {ATR => 'seconds', VAL => $float_re}
    ]}
];

my $ST_START = [
  {ELE => 'mast', RPT => $RPT_ONE, TO => $ST_IN_MAST, ATRS => [
    {ATR => 'version', VAL => qr/^(\d+\.\d+\.\d+)$/},
    {ATR => 'release', VAL => $text_re}
    ]}];

sub new {
  my $classname = shift;
  my $self = {};
  bless($self, $classname);
  $self->_init(@_);
  return $self;
}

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
  $self->{alphabet_ids} = [];
  $self->{alphabet_symbols} = '';
  $self->{sequence_alphabet_symbols} = '';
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
      die("Missing expected element " . $top->{ELE} . ". Found " . $element . " instead\n"); 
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
  # process the attributes
  my @params = ();
  if (defined($top->{ATRS})) {
    # process the attributes
    my %values = @attr_pairs;
    my @expected = @{$top->{ATRS}};
    for (my $i = 0; $i < scalar(@expected); $i++) {
      my $expect = $expected[$i];
      my $attribute = $expect->{ATR};
      my $value = $values{$attribute};
      if (defined($value)) {
        my $handler = (defined($expect->{VAL}) ? $expect->{VAL} : $expect->{OPT});
        if (defined($handler)) {
          if (ref($handler) eq 'Regexp') {
            unless ($value =~ $handler) {
              $self->_error("$element\@$attribute has invalid value \"$value\"");
            } else {
              $value = $1;    
            }
          } elsif (ref($handler) eq 'CODE') {
            eval { $value = $handler->($self, $value); };
            $self->_error("$element\@$attribute has invalid value \"$value\" - $@") if ($@);
          } else {
            warn "Unable to use handler type " . ref($handler) . "\n";
          }
        }
      } else {
        $self->_error("$element\@$attribute missing") if (defined($expect->{VAL}));
      }
      push(@params, $value);
    }
  }
  if (defined($top->{START})) {
    @params = $top->{START}($self, @params, @attr_pairs);
  }
  $top->{PARAMS} = \@params;
  unless ($top->{SILENT}) {
    if (defined($top->{TO})) {
      #has sub states so need to call 'start_'
      my $call_name = 'start_' . (defined($top->{NAME}) ? $top->{NAME} : $element);
      $self->_call($call_name, @params);
    } else {
      # do the callback on end prefixed with the name 'handle_'
    }
  }
  # expand states
  $self->_expand($top->{TO}) if (defined($top->{TO}));
  $self->{text} = (defined($top->{VAL}) ? '' : undef);
}

sub _handle_end {
  my $self = shift;
  my ($expat, $element) = @_;
  my $top = $self->_find($element);
  # process value
  my $value = $self->{text};
  $self->{text} = undef;
  my $handler = $top->{VAL};
  if (defined($handler)) {
    if (ref($handler) eq 'Regexp') {
      unless ($value =~ $handler) {
        $self->_error("$element has invalid value \"$value\"");
      } else {
        $value = $1;    
      }
    } elsif (ref($handler) eq 'CODE') {
      eval { $value = $handler->($self, $value); };
      $self->_error("$element has invalid value \"$value\" - $@") if ($@);
    } else {
      warn "Unable to use handler type " . ref($handler) . "\n";
    }
  }
  my @value_param = (defined($value) ? ($value) : ());

  my @params;
  if (defined($top->{END})) {
    @params = $top->{END}($self, @{$top->{PARAMS}}, @value_param);
  } elsif (defined($top->{TO})) {
    @params = @value_param;
  } else {
    @params = (@{$top->{PARAMS}}, @value_param)
  }

  unless ($top->{SILENT}) {
    my $name = (defined($top->{NAME}) ? $top->{NAME} : $element);
    if (defined($top->{TO})) {
      #has sub states so need to call 'end_'
      $self->_call('end_' . $name, @params);
    } else {
      # call handle
      $self->_call('handle_' . $name, @params);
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
  #print "CALL $call\n";
  #print Dumper(@args);
  if (defined($self->{handlers}->{$call}) &&  !$self->has_errors()) {
    $self->{handlers}->{$call}($self->{userdata}, @args);
  }
}

##############################################################################
#                           HANDLE ELEMENTS
##############################################################################

sub _start_command_line {
  my ($self) = @_;
  $self->{args} = [];
}

sub _end_command_line {
  my ($self) = @_;
  $self->_call('handle_command_line', @{$self->{args}});
}

sub _handle_command_line_arg {
  my ($self, $arg) = @_;
  push(@{$self->{args}}, $arg);
}

sub _start_alphabet {
  my ($self, $name) = @_;
  $self->{alphabet} = new Alphabet();
  $self->{alphabet}->parse_header($name);
  return ();
}

sub _end_alphabet {
  my ($self) = @_;
  $self->{alphabet}->parse_done();
  $self->_call('handle_alphabet', $self->{alphabet});
  return ();
}

sub _alphabet_letter {
  my ($self, $id, $symbol, $aliases, $complement, $equals, $name, $colour) = @_;
  $colour = hex($colour) if defined $colour;
  # store IDs of core alphabet
  $self->{alphabet}->parse_symbol($symbol, $name, $colour, $complement, $equals, $aliases);
  push(@{$self->{alphabet_ids}}, $id) unless (defined($equals));
  $self->{alphabet_symbols} .= $symbol;
  $self->{alphabet_symbols} .= $aliases if defined($aliases);
  $self->{not_motif_sym_re} = undef;
  return ();
}

sub _start_sequence_alphabet {
  my ($self, $name) = @_;
  $self->{sequence_alphabet} = new Alphabet();
  $self->{sequence_alphabet}->parse_header($name);
  return ();
}

sub _end_sequence_alphabet {
  my ($self) = @_;
  $self->{sequence_alphabet}->parse_done();
  $self->_call('handle_sequence_alphabet', $self->{sequence_alphabet});
  return ();
}

sub _sequence_alphabet_letter {
  my ($self, $id, $symbol, $aliases, $complement, $equals, $name, $colour) = @_;
  $colour = hex($colour) if defined $colour;
  # store IDs of sequence alphabet
  $self->{sequence_alphabet}->parse_symbol($symbol, $name, $colour, $complement, $equals, $aliases);
  $self->{sequence_alphabet_symbols} .= $symbol;
  $self->{sequence_alphabet_symbols} .= $aliases if defined($aliases);
  $self->{not_sequence_sym_re} = undef;
  return ();
}

sub _handle_ele_background {
  my ($self, %attrs) = @_;
  my $from = $self->_valid(\%attrs, 'background', 'from', qr/^(sequence|file|preset)$/);
  my $file;
  $file = $self->_valid(\%attrs, 'background', 'file', qr/^(.*\S.*)$/) if ($from eq 'file');
  my @probs = ();
  for (my $i = 0; $i < scalar(@{$self->{alphabet_ids}}); $i++) {
    my $prob = $self->_valid(\%attrs, 'background', $self->{alphabet_ids}->[$i], $num_re);
    push(@probs, $prob);
  }
  return ($from, $file, @probs);
}

sub _handle_ele_motif_db_background {
  my ($self, %attrs) = @_;
  my @probs = ();
  for (my $i = 0; $i < scalar(@{$self->{alphabet_ids}}); $i++) {
    my $prob = $self->_valid(\%attrs, 'background', $self->{alphabet_ids}->[$i], $num_re);
    push(@probs, $prob);
  }
  $self->{motif_bg} = \@probs;
}

sub _end_ele_motif_db {
  my ($self, $source, $name, $last_mod_date) = @_;
  $self->_call('handle_motif_db', $source, $name, $last_mod_date, $self->{motif_bg});
}

sub _start_ele_motif {
  my ($self, $db, $id, $alt, $length, $nsites, $evalue, $bad, $url) = @_;
  $self->{matrix} = [];
  return ($db, $id, $alt, $length, $nsites, $evalue, $bad, $url);
}

sub _end_ele_motif {
  my ($self, $db, $id, $alt, $length, $nsites, $evalue, $bad, $url) = @_;
  $self->_call('handle_motif', $db, $id, $alt, $length, $nsites, $evalue, $bad, $url, $self->{matrix});
  return ();
}

sub _start_ele_pos {
  my ($self, %attrs) = @_;
  my @probs = ();
  for (my $i = 0; $i < scalar(@{$self->{alphabet_ids}}); $i++) {
    my $prob = $self->_valid(\%attrs, 'pos', $self->{alphabet_ids}->[$i], $num_re);
    push(@probs, $prob);
  }
  push(@{$self->{matrix}}, [@probs]);
  return ();
}

sub _pvalue {
  my ($self, $value) = @_;
  if ($value =~ $num_trim_re) {
    my $num = $1 + 0;
    if ($num < 0 || $num > 1) {
      die("not in range 0 to 1\n");
    }
    return $1;
  }
  die("not a number\n");
}

sub _evalue {
  my ($self, $value) = @_;
  if ($value =~ $num_trim_re) {
    my $num = $1 + 0;
    if ($num < 0) {
      die("should not be negative\n");
    }
    return $1;
  }
  die("not a number\n");
}

sub _yn {
  my ($self, $value) = @_;
  if ($value eq 'y') {
    return 1;
  } elsif ($value eq 'n') {
    return 0;
  }
  die("expected y or n\n");
}

sub _make_neg_sym_re {
  my ($syms) = @_;
  unless ($syms =~ m/[A-Z]/ && $syms =~ m/[a-z]/) {
    my @symlist = split('', $syms);
    $syms = '';
    foreach my $sym (@symlist) {
      $syms .= $sym;
      if ($sym =~ m/[A-Za-z]/) {
        my $copied = $sym;
	$copied =~ tr/A-Za-z/a-zA-Z/;
	$syms .= $copied;
      }
    }
  }
  return qr/([^\Q$syms\E])/;
}

sub _motif_seq {
  my ($self, $value) = @_;
  my $seq = $value;
  $seq =~ s/\s//g;
  $self->{not_motif_sym_re} = &_make_neg_sym_re($self->{alphabet_symbols}) unless (defined($self->{not_motif_sym_re}));
  if ($seq =~ $self->{not_motif_sym_re}) {
    die("contains non-alphabet symbol $1\n");
  }
  return $seq;
}

sub _sequence_seq {
  my ($self, $value) = @_;
  my $seq = $value;
  my $symbols = $self->{sequence_alphabet_symbols};
  $symbols = $self->{alphabet_symbols} unless length($symbols) > 0;
  $seq =~ s/\s//g;
  $self->{not_sequence_sym_re} = &_make_neg_sym_re($symbols) unless (defined($self->{not_sequence_sym_re}));
  if ($seq =~ $self->{not_sequence_sym_re}) {
    die("contains non-alphabet symbol $1\n");
  }
  return $seq;
}
