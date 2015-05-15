package CheckingSAX;

use strict;
use warnings;

require Exporter;
our @ISA = qw(Exporter);
our @EXPORT = qw($RPT_ONE $RPT_OPT $RPT_ALO $RPT_ANY);
our @EXPORT_OK = qw();

use Data::Dumper;
use XML::Parser::Expat;

our $RPT_ONE = 0; # occur once only (default)
our $RPT_OPT = 1; # optionaly occur once
our $RPT_ALO = 2; # repeat one or more times
our $RPT_ANY = 3; # repeat any number of times

sub new {
  my $classname = shift;
  my $self = {};
  bless($self, $classname);
  $self->_init(@_);
  return $self;
}

sub set_handlers {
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

# sub classes should override this method
sub _xml_def {
  return [];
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
  $self->_expand($self->_xml_def());
  $self->set_handlers(%handlers);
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
  } elsif (defined($top->{WATCH})) {
    $top->{WATCH}($self, @params, @attr_pairs);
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

sub _call {
  my $self = shift;
  my ($call, @args) = @_;
  #print "CALL $call\n";
  #print Dumper(@args);
  if (defined($self->{handlers}->{$call}) && !$self->has_errors()) {
    $self->{handlers}->{$call}($self->{userdata}, @args);
  }
}

sub _valid {
  my $self = shift;
  my ($attrs_or_value, $elem, $attr, $pattern, $optional) = @_;
  my $value;
  if (ref($attrs_or_value) eq 'HASH') {
    $value = $attrs_or_value->{$attr};
  } else {
    $value = $attrs_or_value;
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
