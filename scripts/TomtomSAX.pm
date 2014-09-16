package TomtomSAX;

use strict;
use warnings;

require Exporter;
our @ISA = qw(Exporter);
our @EXPORT_OK = qw();

use Data::Dumper;
use XML::Parser::Expat;
use Scalar::Util qw(looks_like_number);

my $num_re = qr/^((?:[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)|inf)$/;
my $num_trim_re = qr/^\s*((?:[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)|inf)\s*$/;
my $int_re = qr/^(\d+)$/;
my $int_trim_re = qr/^\s*(\d+)\s*$/;
my $float_re = qr/^(\d+(?:\.\d+)?)$/;
my $float_trim_re = qr/^\s*(\d+(?:\.\d+)?)\s*$/;
my $trim_re = qr/^\s*(.*?)\s*$/;
my $text_re = qr/^(.*\S.*)$/;
my $nospace_re = qr/^(\S+)$/;

my $RPT_ONE = 0; # occur once only (default)
my $RPT_OPT = 1; # optionaly occur once
my $RPT_ALO = 2; # repeat one or more times
my $RPT_ANY = 3; # repeat any number of times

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
  $self->{parser}->parse_more($buffer);
}

sub parse_done {
  my $self = shift;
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
  $self->{alphabet} = [];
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
  #print $call, ' ', join(' ', map {defined($_) ? $_ : "undef" } @args), "\n";
  if (defined($self->{handlers}->{$call}) &&  !$self->has_errors()) {
    $self->{handlers}->{$call}($self->{userdata}, @args);
  } else {
    if ($self->has_errors()) {
      #print "Skipping $call due to error\n";
    } else {
      #print "No handler defined for $call\n";
    }
  }
}

sub _start_ele_tomtom {
  my ($self, %attrs) = @_;
  my $release = $self->_valid(\%attrs, 'tomtom', 'release', $text_re);
  my ($vmajor, $vminor, $vpatch) = $self->_valid(\%attrs, 'tomtom', 'version', qr/^(\d+)(?:\.(\d+)(?:\.(\d+))?)?$/);
  $vminor = 0 unless defined($vminor);
  $vpatch = 0 unless defined($vpatch);
  $self->_call('start_tomtom', $vmajor, $vminor, $vpatch, $release);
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

