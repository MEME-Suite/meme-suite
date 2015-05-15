package TomtomSAX;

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

my $ST_IN_QUERY = [
  {ELE => 'target', RPT => $RPT_ANY, ATRS => [
      {ATR => 'idx', VAL => $int_re},
      {ATR => 'rc', OPT => qr/^([yn])$/},
      {ATR => 'off', VAL => qr/^(-?\d+)$/},
      {ATR => 'pv', VAL => $num_re},
      {ATR => 'ev', VAL => $num_re},
      {ATR => 'qv', VAL => $num_re}]}
];
my $ST_IN_MATCHES = [
  {ELE => 'query', RPT => $RPT_ANY, TO => $ST_IN_QUERY, ATRS => [
      {ATR => 'idx', VAL => $int_re}]}
];
my $ST_IN_MOTIF = [
  {ELE => 'pos', RPT => $RPT_ALO, START => \&_start_ele_pos}, 
];
my $ST_IN_MOTIFS = [
  {ELE => 'motif', RPT => $RPT_ANY, TO => $ST_IN_MOTIF, ATRS => [
      {ATR => 'db', VAL => $int_re},
      {ATR => 'id', VAL => $nospace_re},
      {ATR => 'alt', OPT => $nospace_re},
      {ATR => 'length', VAL => $int_re},
      {ATR => 'nsites', OPT => $int_re},
      {ATR => 'evalue', OPT => $num_re},
      {ATR => 'url', OPT => $nospace_re}]}
];
my $ST_IN_DBS = [
  {ELE => 'db', RPT => $RPT_ALO, ATRS => [
      {ATR => 'source', VAL => $text_re},
      {ATR => 'name', VAL => $text_re},
      {ATR => 'loaded', VAL => $int_re},
      {ATR => 'excluded', VAL => $int_re},
      {ATR => 'last_mod_date', VAL => $text_re}]}
];
my $ST_IN_ALPHABET = [
  {ELE => 'letter', RPT => $RPT_ALO, WATCH => \&_watch_ele_letter, ATRS => [
      {ATR => 'id', VAL => qr/^([A-Za-z]|n[0-9]|x[A-Z0-9]{2})$/},
      {ATR => 'symbol', VAL => qr/^([!-~])$/},
      {ATR => 'aliases', OPT => qr/^([!-~]+)$/},
      {ATR => 'complement', OPT => qr/^([!-~])$/},
      {ATR => 'equals', OPT => qr/^((?:[!-~]{2,})?)$/},
      {ATR => 'name', OPT => $text_re},
      {ATR => 'colour', OPT => qr/^([A-F0-9]{6})$/}]}
];
my $ST_IN_MODEL = [
  {ELE => 'command_line', VAL => $text_re},
  {ELE => 'distance_measure', ATRS => [
      {ATR => 'value', VAL => qr/^(pearson|allr|ed|kullback|sandelin|blic1|blic5|llr1|llr5)$/}]},
  {ELE => 'threshold', VAL => $num_re, ATRS => [
      {ATR => 'type', VAL => qr/^(qvalue|evalue)$/}]},
  {ELE => 'alphabet', TO => $ST_IN_ALPHABET, ATRS => [
      {ATR => 'name', VAL => $text_re}]},
  {ELE => 'strands', VAL => qr/^(both|forward|none)$/},
  {ELE => 'background', START => \&_start_ele_background},
  {ELE => 'host', VAL => $trim_re},
  {ELE => 'when', VAL => $trim_re},
  {ELE => 'description', RPT => $RPT_OPT, VAL => $trim_re}
];
my $ST_IN_TOMTOM = [
  {ELE => 'model', TO => $ST_IN_MODEL}, 
  {ELE => 'query_dbs', TO => $ST_IN_DBS},
  {ELE => 'target_dbs', TO => $ST_IN_DBS},
  {ELE => 'queries', TO => $ST_IN_MOTIFS},
  {ELE => 'targets', TO => $ST_IN_MOTIFS},
  {ELE => 'matches', TO => $ST_IN_MATCHES},
  {ELE => 'runtime', ATRS => [
      {ATR => 'cycles', VAL => $int_re}, 
      {ATR => 'seconds', VAL => $float_re}]}
];
my $ST_START = [
  {ELE => 'tomtom', TO => $ST_IN_TOMTOM, START => \&_start_ele_tomtom}];

sub _xml_def {
  return $ST_START;
}

#
# hook '_call' to print some debugging information
#
#sub _call {
#  my $self = shift;
#  print "CALL $_[0](";
#  {
#    local $Data::Dumper::Terse = 1;
#    local $Data::Dumper::Indent = 0;
#    print Dumper(@_[1 .. $#_]);
#  }
#  print ")\n";
#  $self->SUPER::_call(@_);
#}

sub _init {
  my $self = shift;
  $self->{alphabet} = [];
  $self->SUPER::_init(@_);
}

sub _start_ele_tomtom {
  my ($self, %attrs) = @_;
  my $release = $self->_valid(\%attrs, 'tomtom', 'release', $text_re);
  my ($vmajor, $vminor, $vpatch) = $self->_valid(\%attrs, 'tomtom', 'version', qr/^(\d+)(?:\.(\d+)(?:\.(\d+))?)?$/);
  $vminor = 0 unless defined($vminor);
  $vpatch = 0 unless defined($vpatch);
  return ($vmajor, $vminor, $vpatch, $release);
}

sub _watch_ele_letter {
  my ($self, $id, $symbol, $aliases, $complement, $equals, $name, $colour) = @_;
  # store IDs of core alphabet
  push(@{$self->{alphabet}}, $id) unless (defined($equals));
}

sub _start_ele_background {
  my ($self, %attrs) = @_;
  my $from = $self->_valid(\%attrs, 'background', 'from', qr/^(first_target|file)$/);
  my $file;
  my $last_mod;
  if ($from eq 'file') {
    $file = $self->_valid(\%attrs, 'background', 'file', $text_re);
    $last_mod = $self->_valid(\%attrs, 'background', 'last_mod_date', $text_re);
  }
  my @probs = ();
  for (my $i = 0; $i < scalar(@{$self->{alphabet}}); $i++) {
    my $prob = $self->_valid(\%attrs, 'background', $self->{alphabet}->[$i], $num_re);
    push(@probs, $prob);
  }
  return ($from, $file, $last_mod, @probs);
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

