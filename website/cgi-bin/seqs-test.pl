#!@WHICHPERL@

use strict;
use warnings;

use lib qw(@PERLLIBDIR@);

use CGI qw(:standard);
use HTML::Template;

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
$logger->trace("Starting seqs-test CGI") if $logger;

# setup constants
$CGI::POST_MAX = 1024 * 1024 * 55; # Limit post to 55MB
$CGI::DISABLE_UPLOADS = 0; # Allow file uploads

&process_request();
exit(0);

sub process_request {
  $logger->trace("call process_request") if $logger;
  my $q = CGI->new;
  &display_form($q);
}

#
# display the form
#
sub display_form {
  $logger->trace("call display_form") if $logger;
  my ($q) = @_;

  #open the template
  my $seqs_template = HTML::Template->new(filename => 'seqs.tmpl');
  my $page_template = HTML::Template->new(filename => 'seqs-test.tmpl');

  #fill in parameters
  $seqs_template->param(test => "Include 1");
  $page_template->param(seqs1 => $seqs_template->output);
  $seqs_template->param(test => "Include 2");
  $page_template->param(seqs2 => $seqs_template->output);

  #output the html
  print $q->header, $page_template->output;
}

