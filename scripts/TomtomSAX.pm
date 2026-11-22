package TomtomSAX;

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

# Check the common form of a target's attributes in one pass: the same values
# the full checks accept and return, otherwise undef (full checks then run).
my $fast_yn = {y => 1, n => 0};
sub _fast_target {
  my ($attrs) = @_;
  my ($idx, $rc, $off, $pv, $ev, $qv) = @{$attrs}{qw(idx rc off pv ev qv)};
  return undef unless (defined($idx) && defined($off) && defined($pv) && defined($ev) && defined($qv));
  return undef unless ($idx =~ /^[0-9]+\z/ && $off =~ /^-?[0-9]+\z/);
  my $rcv;
  if (defined($rc)) {
    $rcv = $fast_yn->{$rc};
    return undef unless (defined($rcv));
  }
  my $sci = qr/[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?\z/;
  return undef unless ($pv =~ /^$sci/ && $ev =~ /^$sci/ && $qv =~ /^$sci/);
  return undef if ($pv + 0 > 1 || $qv + 0 > 1);
  return [$idx, $rcv, $off, $pv, $ev, $qv];
}

my $ST_IN_QUERY = [
  {ELE => 'target', RPT => $RPT_ANY, FAST => \&_fast_target, ATRS => [
      {ATR => 'idx', VAL => $int_re},
      {ATR => 'rc', OPT => \&_value_yn},
      {ATR => 'off', VAL => qr/^(-?\d+)$/},
      {ATR => 'pv', VAL => \&_value_pvalue},
      {ATR => 'ev', VAL => \&_value_evalue},
      {ATR => 'qv', VAL => \&_value_pvalue}]}
];
my $ST_IN_MATCHES = [
  {ELE => 'query', RPT => $RPT_ANY, TO => $ST_IN_QUERY, ATRS => [
      {ATR => 'idx', VAL => $int_re}]}
];
my $ST_IN_MOTIF = [
  {ELE => 'pos', RPT => $RPT_ALO, ATRS => [\&_get_alphabet_atrs]}, 
];
my $ST_IN_MOTIFS = [
  {ELE => 'motif', RPT => $RPT_ANY, TO => $ST_IN_MOTIF, ATRS => [
      {ATR => 'db', VAL => $int_re},
      {ATR => 'id', VAL => $nospace_re},
      {ATR => 'alt', OPT => $nospace_re},
      {ATR => 'length', VAL => $int_re},
      {ATR => 'nsites', OPT => $num_re},
      {ATR => 'evalue', OPT => \&_value_evalue},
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
my $ST_IN_MODEL = [
  {ELE => 'command_line', VAL => $text_re},
  {ELE => 'distance_measure', ATRS => [
      {ATR => 'value', VAL => qr/^(pearson|allr|ed|kullback|sandelin|blic1|blic5|llr1|llr5)$/}]},
  {ELE => 'threshold', VAL => \&_value_evalue, ATRS => [
      {ATR => 'type', VAL => qr/^(qvalue|evalue)$/}]},
  &_struc_alphabet(ATRS_AS => 'alphabet_atrs'),
  {ELE => 'strands', VAL => qr/^(both|forward|none)$/},
  {ELE => 'background', ATRS => [
      #{ATR => 'from', VAL => qr/^(--query--|file)$/},
      {ATR => 'from', VAL => $trim_re},
      {ATR => 'file', OPT => $text_re},
      \&_get_alphabet_atrs
    ], WATCH => \&_watch_ele_background},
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
  {ELE => 'tomtom', TO => $ST_IN_TOMTOM, ATRS => [
      {ATR => 'version', VAL => qr/^(\d+)\.(\d+)\.(\d+)$/, EXPAND => 3},
      {ATR => 'release', VAL => $text_re}
    ]}];

# Runs of target lines in tomtom's own exact layout bypass expat. Each line is
# checked as _fast_target checks it and reaches the handler as the SAX would
# deliver it; anything else, and any run outside a query's target list, goes to
# expat as before. Chunks are cut at line ends and the tail is carried over.
my $sci_pat = '[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?';
my $target_line_re = qr/^ {6}<target idx="([0-9]+)"(?: rc="([yn])")? off="(-?[0-9]+)" pv="($sci_pat)" ev="($sci_pat)" qv="($sci_pat)"\/>\n/m;
my $target_run_re = qr/(?:$target_line_re)+/m;
my $SAX_DEBUG_ON = !!($ENV{'SAX_DEBUG'});

# Feeds whole lines one at a time through parse_more, so that an error a line
# leaves stops the parse at the next line, as it did when every line was read
# and parsed separately.
sub _feed_lines {
  my $self = shift;
  my ($text) = @_;
  while ($text =~ /([^\n]*\n)/g) {
    $self->parse_more($1);
  }
}

sub parse_fast {
  my $self = shift;
  my ($buffer) = @_;
  # dies, as parse_more does, when an earlier chunk left errors
  $self->parse_more('') if (@{$self->{errors}});
  $buffer = $self->{carry} . $buffer if (length($self->{carry}));
  my $end = rindex($buffer, "\n");
  if ($end < 0) {
    $self->{carry} = $buffer;
    return;
  }
  $self->{carry} = substr($buffer, $end + 1);
  substr($buffer, $end + 1) = '' ;
  if ($SAX_DEBUG_ON) {
    $self->_feed_lines($buffer);
    return;
  }
  my $from = 0;
  while ($buffer =~ /$target_run_re/g) {
    my ($rs, $re) = ($-[0], $+[0]);
    $self->_feed_lines(substr($buffer, $from, $rs - $from)) if ($rs > $from);
    $from = $rs;
    my $top = $self->{expected}->[-1];
    if (!@{$self->{errors}} && !$self->{quiet} && defined($top) && $top->{ELE} eq 'target' &&
        !defined($top->{START}) && !defined($top->{WATCH}) && !$top->{HANDLE}) {
      my $handler = $self->{handlers}->{handle_target};
      my $run_handler = $self->{handlers}->{handle_target_run};
      my @v = (substr($buffer, $rs, $re - $rs) =~ /$target_line_re/g);
      my $n = scalar(@v) / 6;
      my $ok = 0;
      # a value the full checks reject: that line and the rest go to expat
      while ($ok < $n && !($v[6 * $ok + 3] + 0 > 1 || $v[6 * $ok + 5] + 0 > 1)) {
        $ok += 1;
      }
      for (my $i = 0; $i < $ok; $i++) {
        my $rc = $v[6 * $i + 1];
        $v[6 * $i + 1] = (defined($rc) ? ($rc eq 'y' ? 1 : 0) : undef);
      }
      if ($ok) {
        splice(@v, 6 * $ok) if ($ok < $n);
        if (defined($run_handler)) {
          $run_handler->($self->{userdata}, \@v);
        } elsif (defined($handler)) {
          $handler->($self->{userdata}, @v[6 * $_ .. 6 * $_ + 5]) for (0 .. $ok - 1);
        }
        $top->{SEEN} += $ok;
        $top->{PARAMS} = [@v[6 * ($ok - 1) .. 6 * $ok - 1]];
        # the lines taken are the first $ok of the run
        my $pos = $rs;
        for (1 .. $ok) { $pos = index($buffer, "\n", $pos) + 1; }
        $from = $pos;
      }
    }
    if ($from < $re) {
      $self->_feed_lines(substr($buffer, $from, $re - $from));
      $from = $re;
    }
    pos($buffer) = $re;
  }
  $self->_feed_lines(substr($buffer, $from)) if ($from < length($buffer));
}

sub parse_done {
  my $self = shift;
  if (length($self->{carry})) {
    my $rest = $self->{carry};
    $self->{carry} = '';
    $self->parse_more($rest);
  }
  $self->SUPER::parse_done(@_);
}

sub _xml_def {
  return $ST_START;
}

sub _init {
  my $self = shift;
  $self->{alphabet} = [];
  $self->{carry} = '';
  $self->SUPER::_init(@_);
}

sub _get_alphabet_atrs {
  return @{$_[0]->{alphabet_atrs}};
}

sub _watch_ele_background {
  my ($self, $attrs, $from, $file, @probs) = @_;
  if ($from eq 'file') {
    $self->_error('background/@file missing') unless defined $file;
  }
}

1;
