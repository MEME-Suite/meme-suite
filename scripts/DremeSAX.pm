package DremeSAX;

use base 'CheckingSAX';

use strict;
use warnings;

use CheckingSAX;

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
  {ELE => 'pos', RPT => $RPT_ALO, START => \&_start_ele_pos}, 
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
  {ELE => 'letter', RPT => $RPT_ALO, WATCH => \&_watch_ele_letter, ATRS => [
    {ATR => 'id', VAL => $sym_id_re},
    {ATR => 'symbol', VAL => $sym_re},
    {ATR => 'aliases', OPT => $syms_re},
    {ATR => 'complement', OPT => $sym_re},
    {ATR => 'equals', OPT => $syms_re},
    {ATR => 'name', OPT => $text_re},
    {ATR => 'colour', OPT => qr/^([0-9A-F]{6})$/}
  ]}];
my $ST_IN_MODEL = [
  {ELE => 'command_line', VAL => $text_re},
  {ELE => 'positives', ATRS => [
      {ATR => 'name'},
      {ATR => 'count', VAL => $int_re},
      {ATR => 'file'},
      {ATR => 'last_mod_date'}
    ]},
  {ELE => 'negatives', START => \&_start_ele_negatives},
  {ELE => 'alphabet', TO => $ST_IN_ALPHABET, ATRS => [
      {ATR => 'name', VAL => $text_re}
    ]},
  {ELE => 'strands', VAL => qr/^(both|given|none)$/},
  {ELE => 'background', START => \&_start_ele_background},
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
  {ELE => 'dreme', TO => $ST_IN_DREME, START => \&_start_ele_dreme}];

sub _xml_def {
  return $ST_START;
}

sub _init {
  my $self = shift;
  $self->{alphabet} = [];
  $self->SUPER::_init(@_);
}

sub _start_ele_dreme {
  my ($self, %attrs) = @_;
  my $release = $self->_valid(\%attrs, 'dreme', 'release', $text_re);
  my ($vmajor, $vminor, $vpatch) = $self->_valid(\%attrs, 'dreme', 'version', qr/^(\d+)(?:\.(\d+)(?:\.(\d+))?)?$/);
  $vminor = 0 unless defined($vminor);
  $vpatch = 0 unless defined($vpatch);
  return ($vmajor, $vminor, $vpatch, $release);
}

sub _watch_ele_letter {
  my ($self, $id, $symbol, $aliases, $complement, $equals, $name, $colour) = @_;
  # store IDs of core alphabet
  push(@{$self->{alphabet}}, $id) unless (defined($equals));
}

sub _start_ele_negatives {
  my ($self, %attrs) = @_;
  my $name = $self->_valid(\%attrs, 'negatives', 'name', $text_re);
  my $count = $self->_valid(\%attrs, 'negatives', 'count', $int_re);
  my $from = $self->_valid(\%attrs, 'negatives', 'from', qr/^(file|shuffled)$/);
  my $file;
  my $last_mod;
  if ($from eq 'file') {
    $file = $self->_valid(\%attrs, 'negatives', 'file', $text_re);
    $last_mod = $self->_valid(\%attrs, 'negatives', 'last_mod_date', $text_re);
  }
  return ($name, $count, $from, $file, $last_mod);
}

sub _start_ele_background {
  my ($self, %attrs) = @_;
  $self->_valid(\%attrs, 'background', 'from', qr/^(dataset)$/);
  my @probs = ();
  for (my $i = 0; $i < scalar(@{$self->{alphabet}}); $i++) {
    my $prob = $self->_valid(\%attrs, 'background', $self->{alphabet}->[$i], $num_re);
    push(@probs, $prob);
  }
  return (@probs);
}

sub _start_ele_pos {
  my ($self, %attrs) = @_;
  my @probs = ();
  for (my $i = 0; $i < scalar(@{$self->{alphabet}}); $i++) {
    my $prob = $self->_valid(\%attrs, 'pos', $self->{alphabet}->[$i], $num_re);
    push(@probs, $prob);
  }
  return (@probs);
}
