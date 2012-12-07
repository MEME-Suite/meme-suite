#!@WHICHPERL@

use strict;
use warnings;

use CGI;
use SOAP::WSDL; ## Requires version 2.0 or later of SOAP::WSDL
use MyInterfaces::RSATWebServices::RSATWSPortType;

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

sub process_request {
  $logger->trace("call process_request") if $logger;
  my $cgi = CGI->new;

  # WSDL location
  my $server = 'http://rsat.scmbb.ulb.ac.be/rsat/web_services';

  # Service call
  my $soap=MyInterfaces::RSATWebServices::RSATWSPortType->new();

  # Service arguments
  my %args = (output => 'client', format => 'tab');

  # Send the request to the server
  my $som = $soap->supported_organisms({'request' => \%args});

  # Respond with the result
  unless ($som) {
    $logger->error("Bad response from supported_organisms SOAP call. Fault code: ", 
      $som->get_faultcode(), " Fault message: ", $som->get_faultstring()) if $logger;
    print $cgi->header(-type=>'text/plain',-status=>'502 Bad Gateway',-charset=>'utf-8',-expires=>'now');
    printf "A fault (%s) occured: %s\n", $som->get_faultcode(), $som->get_faultstring();
  } else {
    $logger->trace("Good response from supported_organisms SOAP call.") if $logger;
    print $cgi->header(-type=>'text/plain',-expires=>'+1d',-charset=>'utf-8');
    my $results = $som->get_response();
    print $results->get_client();
  }
}
