#!@WHICHPERL@

use strict;
use warnings;

use CGI;
use HTML::Parser;
use LWP::UserAgent;

# Setup logging
my $logger = undef;
eval {
  require Log::Log4perl;
  Log::Log4perl->import();
};
unless ($@) {
  Log::Log4perl::init('@APPCONFIGDIR@/logging.conf');
  $logger = Log::Log4perl->get_logger('meme.cgi.memechip');
  $SIG{__DIE__} = sub {
    return if ($^S);
    $logger->fatal(@_);
    die @_;
  };
}
$logger->trace("Starting get_rsat_organisms CGI") if $logger;


# setup constants
$CGI::POST_MAX = 1024 * 100; # Limit post to 100kB
$CGI::DISABLE_UPLOADS = 1; # Disallow file uploads
# process
&process_request();
# done
$logger->trace("Done get_rsat_organisms CGI") if $logger;
exit(0);

sub start_elem {
  my ($organisms_ref, $in_organisms_ref, $tagname, $attrs) = @_;
  if ($tagname eq 'select') {
    if ($attrs->{'name'} eq 'organism') {
      ${$in_organisms_ref} = 1;
    }
  } elsif ($tagname eq 'option') {
    if (${$in_organisms_ref}) {
      push(@{$organisms_ref}, $attrs->{value});
    }
  }
}

sub end_elem {
  my ($in_organisms_ref, $tagname) = @_;
  if ($tagname eq 'select') {
    ${$in_organisms_ref} = 0;
  }
}
sub process_request {
  $logger->trace("call process_request") if $logger;
  my $cgi = CGI->new;

  my $url = 'http://rsat.ulb.ac.be/rsat/retrieve-ensembl-seq_form.cgi';

  my $in_organisms = 0;
  my @organisms = ();

  # Create a user agent object
  my $ua = LWP::UserAgent->new;

  my $response = $ua->get($url);
  die $response->status_line unless $response->is_success;
  # Respond with the result
  unless ($response->is_success) {
    $logger->error("Bad response from retrieve-ensembl-seq_form.cgi - " . $response->status_line) if $logger;
    print $cgi->header(-type=>'text/plain',-status=>'502 Bad Gateway',-charset=>'utf-8',-expires=>'now');
    print "Failed to read the list of Ensembl Organsims\n", $response->status_line, "\n";
    return;
  }
  my $p = HTML::Parser->new(api_version => 3,
    start_h => [sub {&start_elem(\@organisms, \$in_organisms, @_);}, 'tagname,attr'],
    end_h => [sub {&end_elem(\$in_organisms, @_);}, 'tagname']);
  $p->report_tags('select', 'option');
  $p->parse($response->decoded_content);

  unless(@organisms) {
    $logger->error("Bad response from retrieve-ensembl-seq_form.cgi - No organisms parsed!") if $logger;
    print $cgi->header(-type=>'text/plain',-status=>'502 Bad Gateway',-charset=>'utf-8',-expires=>'now');
    print "Failed to read the list of Ensembl Organsims\nNo organisms parsed!\n";
    return;
  }
  
  $logger->trace("Good response from retrieve-ensembl-seq_form.cgi - " . scalar(@organisms) . " parsed!" ) if $logger;
  print $cgi->header(-type=>'text/plain',-expires=>'+1d',-charset=>'utf-8');
  for (my $i = 0; $i < scalar(@organisms); $i++) {
    print $organisms[$i], "\n";
  }
}
