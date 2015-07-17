package CheckingSAX;

use strict;
use warnings;

require Exporter;
our @ISA = qw(Exporter);
our @EXPORT = qw($RPT_ONE $RPT_OPT $RPT_ALO $RPT_ANY _value_pvalue _value_evalue _value_yn _value_yesno _value_colour);
our @EXPORT_OK = qw();

use Data::Dumper;
use XML::Parser::Expat;
use Carp;

our $RPT_ONE = 0; # occur once only (default)
our $RPT_OPT = 1; # optionaly occur once
our $RPT_ALO = 2; # repeat one or more times
our $RPT_ANY = 3; # repeat any number of times

my $SAX_DEBUG = !!($ENV{'SAX_DEBUG'});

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
  my ($expat, $element, %attributes) = @_;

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
    my @expected = @{$top->{ATRS}};
    PROC_ATTRS: for (my $i = 0; $i < scalar(@expected); $i++) {
      my $expect = $expected[$i];
      if (ref($expect) eq 'CODE') {
        splice(@expected, $i, 1, $expect->($self));
        redo PROC_ATTRS;
      }
      my $attribute = $expect->{ATR};
      my $count = (defined($expect->{TUPLE}) ? $expect->{TUPLE} : $expect->{EXPAND});
      $count = 1 unless (defined $count);
      my $value = $attributes{$attribute};
      if (defined($value)) {
        my $handler = (defined($expect->{VAL}) ? $expect->{VAL} : $expect->{OPT});
        if (defined($handler)) {
          if (ref($handler) eq 'Regexp') {
            unless ($value =~ $handler) {
              $self->_error("$element\@$attribute has invalid value \"$value\"");
            } elsif ($count == 1) {
              $value = $1;    
            } elsif ($count == 2) {
              $value = [$1, $2];
            } elsif ($count == 3) {
              $value = [$1, $2, $3];
            } elsif ($count == 4) {
              $value = [$1, $2, $3, $4];
            } elsif ($count == 5) {
              $value = [$1, $2, $3, $4, $5];
            } elsif ($count == 6) {
              $value = [$1, $2, $3, $4, $5, $6];
            } elsif ($count == 7) {
              $value = [$1, $2, $3, $4, $5, $6, $7];
            } elsif ($count == 8) {
              $value = [$1, $2, $3, $4, $5, $6, $7, $8];
            } elsif ($count == 9) {
              $value = [$1, $2, $3, $4, $5, $6, $7, $8, $9];
            } else {
              die("Value count larger than 9 can not be handled by a regular expression");
            }
          } elsif (ref($handler) eq 'CODE') {
            eval { $value = $handler->($self, $value, $count); };
            $self->_error("$element\@$attribute has invalid value \"$value\" - $@") if ($@);
            if ($count > 1) {
              die("Expected array reference, got " .ref($value)) unless (ref($value) eq 'ARRAY');
              die("Incorrect number of values returned") unless (scalar(@{$value}) == $count);
            }
          } else {
            warn "Unable to use handler type " . ref($handler) . "\n";
          }
        } elsif ($count != 1) {
          die("Expected a handler for a non-unary count");
        }
      } else {
        $self->_error("$element\@$attribute missing") if (defined($expect->{VAL}));
        $value = [(undef) x $count] if ($count > 1);
      }
      unless ($expect->{SILENT}) {
        if (defined($expect->{EXPAND})) {
          push(@params, @{$value});
        } else {
          push(@params, $value);
        }
      }
    }
  }
  if (defined($top->{START})) {
    @params = $top->{START}($self, \%attributes, @params);
  } elsif (defined($top->{WATCH})) {
    $top->{WATCH}($self, \%attributes, @params);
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
  if ($SAX_DEBUG) {
    print "CALL $_[0](";
    {
      local $Data::Dumper::Terse = 1;
      local $Data::Dumper::Indent = 0;
      print Dumper(@_[1 .. $#_]);
    }
    print ")\n";
  }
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

my $sci_re = qr/[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?/;
my $sci_or_inf_re = qr/(?:$sci_re|inf)/;
my $num_re = qr/^([+-]?$sci_or_inf_re)$/;

#
# Check value is a p-value.
#
sub _value_pvalue {
  my ($self, $value) = @_;
  confess("No parameters provided! Check that you used a function reference and didn't call it by mistake!") unless @_;
  confess("Value is undefined") unless defined $value;
  if ($value =~ $num_re) {
    my $num = $1 + 0;
    if ($num < 0 || $num > 1) {
      die("not in range 0 to 1\n");
    }
    return $1;
  }
  die("not a number\n");
}

#
# Check value is an E-value.
#
sub _value_evalue {
  my ($self, $value) = @_;
  confess("No parameters provided! Check that you used a function reference and didn't call it by mistake!") unless @_;
  confess("Value is undefined") unless defined $value;
  if ($value =~ $num_re) {
    my $num = $1 + 0;
    if ($num < 0) {
      die("should not be negative\n");
    }
    return $1;
  }
  die("not a number\n");
}

#
# Check value is either y or n.
# Convert y to boolean true (1) and n to boolean false (0) before returning.
#
sub _value_yn {
  my ($self, $value) = @_;
  confess("No parameters provided! Check that you used a function reference and didn't call it by mistake!") unless @_;
  confess("Value is undefined") unless defined $value;
  if ($value eq 'y') {
    return 1;
  } elsif ($value eq 'n') {
    return 0;
  }
  die("expected y or n\n");
}

#
# Check value is either yes or no.
# Convert yes to boolean true (1) and no to boolean false (0) before returning.
#
sub _value_yesno {
  my ($self, $value) = @_;
  confess("No parameters provided! Check that you used a function reference and didn't call it by mistake!") unless @_;
  confess("Value is undefined") unless defined $value;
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
  confess("No parameters provided! Check that you used a function reference and didn't call it by mistake!") unless @_;
  confess("Value is undefined") unless defined $value;
  return hex($value) if ($value =~ m/^[0-9A-Fa-f]{6}$/);
  die("expected hexadecimal colour value\n");
}
