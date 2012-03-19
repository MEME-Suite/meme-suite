package LoadJson;

use strict;
use warnings;

require Exporter;
our @ISA = qw(Exporter);
our @EXPORT_OK = qw(load_json);

use Fcntl qw(O_RDONLY);
use HtmlJson;

sub load_json {
  my ($json_file) = @_;
  my $info = {sections => {}, stack => []};
  my $parser = new HtmlJson($info);
  $parser->set_handlers(property => \&property, atom => \&atom, 
    start_data => \&start_data, end_data => \&end_data,
    start_object => \&start_object, end_object => \&end_object, 
    start_array => \&start_array, end_array => \&end_array);
  my $fh;
  sysopen($fh, $json_file, O_RDONLY) or die("Failed to open file \"$json_file\".");
  while (<$fh>) {
    $parser->parse_more($_);
  }
  $parser->parse_done();
  close($fh);
  return $info->{sections};
}

sub start_data {
  my ($info, $name) = @_;
  $info->{current_property} = $name;
  $info->{stack} = [$info->{sections}];
}

sub end_data {
  my ($info, $name) = @_;
  pop(@{$info->{stack}});
}

sub property {
  my ($info, $name) = @_;
  $info->{current_property} = $name;
}

sub atom {
  my ($info, $value, $is_null, $is_bool, $is_string, $is_num, $is_int, $is_sci) = @_;
  if (ref($info->{stack}->[-1]) eq "ARRAY") {
    push(@{$info->{stack}->[-1]}, $value);
  } else {
    $info->{stack}->[-1]->{$info->{current_property}} = $value;
  }
}

sub start_object {
  my ($info) = @_;
  if (ref($info->{stack}->[-1]) eq "ARRAY") {
    push(@{$info->{stack}->[-1]}, {});
    push(@{$info->{stack}}, $info->{stack}->[-1]->[-1]);
  } else {
    $info->{stack}->[-1]->{$info->{current_property}} = {};
    push(@{$info->{stack}}, $info->{stack}->[-1]->{$info->{current_property}});
  }
}

sub end_object {
  my ($info) = @_;
  pop(@{$info->{stack}});
}

sub start_array {
  my ($info) = @_;
  if (ref($info->{stack}->[-1]) eq "ARRAY") { 
    push(@{$info->{stack}->[-1]}, []);
    push(@{$info->{stack}}, $info->{stack}->[-1]->[-1]);
  } else {
    $info->{stack}->[-1]->{$info->{current_property}} = [];
    push(@{$info->{stack}}, $info->{stack}->[-1]->{$info->{current_property}});
  }
}

sub end_array {
  my ($info) = @_;
  pop(@{$info->{stack}});
}
