package DremeSAX;

use base 'CheckingSAX';

use strict;
use warnings;

use CheckingSAX;
use Data::Dumper;

my $num_re = qr/^((?:[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)|inf)$/;
my $num_trim_re = qr/^\s*((?:[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)|inf)\s*$/;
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

my $ST_IN_MOTIF = [
  {ELE => 'pos', RPT => $RPT_ALO, ATRS => [\&get_alphabet_atrs]}, 
  {ELE => 'match', RPT => $RPT_ALO, ATRS => [
      {ATR => 'seq', VAL => $syms_re},
      {ATR => 'p', VAL => $int_re},
      {ATR => 'n', VAL => $int_re},
      {ATR => 'pvalue', VAL => $num_re},
      {ATR => 'evalue', VAL => $num_re}
    ]}
];
my $ST_IN_MOTIFS = [
  {ELE => 'motif', RPT => $RPT_ANY, TO => $ST_IN_MOTIF, ATRS => [
      {ATR => 'id', VAL => $nospace_re},
      {ATR => 'seq', VAL => $syms_re},
      {ATR => 'length', VAL => $int_re},
      {ATR => 'nsites', VAL => $int_re},
      {ATR => 'p', VAL => $int_re},
      {ATR => 'n', VAL => $int_re},
      {ATR => 'pvalue', VAL => $num_re},
      {ATR => 'evalue', VAL => $num_re},
      {ATR => 'unerased_evalue', VAL => $num_re}
    ]}];
my $ST_IN_ALPHABET = [
  {ELE => 'letter', RPT => $RPT_ALO, ATRS => [
    {ATR => 'id', VAL => $sym_id_re},
    {ATR => 'symbol', VAL => $sym_re},
    {ATR => 'aliases', OPT => $syms_re},
    {ATR => 'complement', OPT => $sym_re},
    {ATR => 'equals', OPT => $syms_re},
    {ATR => 'name', OPT => $text_re},
    {ATR => 'colour', OPT => qr/^([0-9A-F]{6})$/}
  ], WATCH => \&_watch_ele_letter}];
my $ST_IN_MODEL = [
  {ELE => 'command_line', VAL => $text_re},
  {ELE => 'positives', ATRS => [
      {ATR => 'name'},
      {ATR => 'count', VAL => $int_re},
      {ATR => 'file'},
      {ATR => 'last_mod_date'}
    ]},
  {ELE => 'negatives', ATRS => [
      {ATR => 'name', VAL => $text_re},
      {ATR => 'count', VAL => $int_re},
      {ATR => 'from', VAL => qr/^(file|shuffled)$/},
      {ATR => 'file', OPT => $text_re},
      {ATR => 'last_mod_date', OPT => $text_re},
    ], WATCH => \&_watch_ele_negatives},
  {ELE => 'alphabet', TO => $ST_IN_ALPHABET, ATRS => [
      {ATR => 'name', VAL => $text_re}
    ]},
  {ELE => 'strands', VAL => qr/^(both|given|none)$/},
  {ELE => 'background', ATRS => [
      {ATR => 'from', VAL => qr/^(dataset)$/, SILENT => 1},
      \&get_alphabet_atrs
    ]},
  {ELE => 'stop', ATRS => [
      {ATR => 'evalue', OPT => $num_re}, 
      {ATR => 'count', OPT => $int_re}, 
      {ATR => 'time', OPT => $int_re}]},
  {ELE => 'ngen', VAL => $int_trim_re},
  {ELE => 'add_pv_thresh', VAL => $num_trim_re},
  {ELE => 'seed', VAL => $int_trim_re},
  {ELE => 'host', VAL => $trim_re},
  {ELE => 'when', VAL => $trim_re},
  {ELE => 'description', RPT => $RPT_OPT, VAL => qr/^([\S\s]*)$/}
];
my $ST_IN_DREME = [
  {ELE => 'model', TO => $ST_IN_MODEL}, 
  {ELE => 'motifs', TO => $ST_IN_MOTIFS},
  {ELE => 'run_time', ATRS => [
      {ATR => 'cpu', VAL => $trim_re}, 
      {ATR => 'real', VAL => $float_re}, 
      {ATR => 'stop', VAL => qr/^(evalue|count|time)$/}]}
];
my $ST_START = [
  {ELE => 'dreme', TO => $ST_IN_DREME, ATRS => [
      {ATR => 'version', VAL => qr/^(\d+)\.(\d+)\.(\d+)$/, EXPAND => 3},
      {ATR => 'release', VAL => $text_re}
    ]}];

sub _xml_def {
  return $ST_START;
}

sub _init {
  my $self = shift;
  $self->{alphabet_atrs} = [];
  $self->SUPER::_init(@_);
}

#
# hook '_call' to print some debugging information
#
sub _call {
  my $self = shift;
  print "CALL $_[0](";
  {
    local $Data::Dumper::Terse = 1;
    local $Data::Dumper::Indent = 0;
    print Dumper(@_[1 .. $#_]);
  }
  print ")\n";
  $self->SUPER::_call(@_);
}

sub _watch_ele_letter {
  my ($self, $attrs, $id, $symbol, $aliases, $complement, $equals, $name, $colour) = @_;
  # store IDs of core alphabet (assumes XML is sorted in alphabet order)
  push(@{$self->{alphabet_atrs}}, {ATR => $id, VAL => $num_re}) unless (defined($equals));
}

sub _watch_ele_negatives {
  my ($self, $attrs, $name, $count, $from, $file, $last_mod) = @_;
  if ($from eq 'file') {
    $self->_error('negatives/@file missing') unless defined $file;
    $self->_error('negatives/@last_mod missing') unless defined $last_mod;
  }
}

sub get_alphabet_atrs {
  return @{$_[0]->{alphabet_atrs}};
}
