#!@WHICHPERL@
# Author: Timothy Bailey
##
## $Id$
##
## $Log:$
## $Rev$ $Date$ $Author$
## new meme form-submission file, which integrates with opal
##
##

use strict;
use warnings;

use lib qw(@PERLLIBDIR@);

use CGI qw(:standard);
use File::Basename qw(fileparse);
use MIME::Base64;
use SOAP::Lite;

use Globals;
use OpalServices;
use OpalTypes;
use MemeWebUtils qw(get_safe_name get_safe_file_name loggable_date);

# Setup logging
my $logger = undef;
eval {
  require Log::Log4perl;
  Log::Log4perl->import();
};
unless ($@) {
  Log::Log4perl::init('@APPCONFIGDIR@/logging.conf');
  $logger = Log::Log4perl->get_logger('meme.cgi.meme');
  $SIG{__DIE__} = sub {
    return if ($^S);
    $logger->fatal(@_);
    die @_;
  };
}
$logger->trace("Starting MEME CGI") if $logger;

# setup constants
$CGI::POST_MAX = 1024 * 1024 * 10; # Limit post to 10MB
$CGI::DISABLE_UPLOADS = 0; # Allow file uploads
my $VERSION = '@S_VERSION@';
my $PROGRAM = "MEME";
my $BIN_DIR = "@MEME_DIR@/bin"; # directory for executables 
my $MEME_SERVICE_URL = "@OPAL@/MEME_@S_VERSION@";
my $HELP_EMAIL = '@contact@';

&process_request();
exit(0);

sub process_request {
  $logger->trace("call process_request") if $logger;
  my $q = CGI->new;
  my $utils = new MemeWebUtils($PROGRAM, $BIN_DIR);
  
  unless (defined $q->param('target_action')) { # display the form
    &display_form($utils, $q);
  } else { # try to submit to the webservice
    my $data = &check_parameters($utils, $q);
    if (!$utils->has_errors()) {
      &submit_to_opal($utils, $q, $data);
    } else {
      $utils->print_tailers();
    }
  }
}


#
# display the form
#
sub display_form {
  $logger->trace("call display_form") if $logger;
  my ($utils, $q) = @_;

  #open the template
  my $template = HTML::Template->new(filename => 'meme.tmpl');

  #fill in parameters
  $template->param(version => $VERSION);
  $template->param(help_email => $HELP_EMAIL);

  if (!$utils->has_errors()) { # output the html
    print $q->header, $template->output;
  } else { # finish off the errors
    $utils->print_tailers();
  }
}

#
# check the parameters and whine if any are bad
#
sub check_parameters {
  $logger->trace("call check_parameters") if $logger;
  my ($utils, $q) = @_;
  my %d = ();
  my $alpha;
  my $name;
  my $shuffle;
  my $use_pasted;

  $shuffle = $utils->param_bool($q, 'shuffle');

  # get the input sequences
  $use_pasted = $utils->param_bool($q, 'use_pasted');
  ($d{SEQS_DATA}, $alpha, $d{SEQS_COUNT}, $d{SEQS_MIN}, 
    $d{SEQS_MAX}, $d{SEQS_AVG}, $d{SEQS_TOTAL}) = 
  $utils->get_sequence_data(
    scalar $q->param('pasted_sequences'), scalar $q->param('sequences'),
    MAX => $MAXDATASET, SHUFFLE => $shuffle,
    PASTE => $use_pasted);
  # get the input sequences name
  $name = 'sequences';
  $d{SEQS_ORIG_NAME} = ($use_pasted ? $name : fileparse($q->param('sequences')));
  $d{SEQS_NAME} = get_safe_name($d{SEQS_ORIG_NAME}, $name, 2);

  # get the motif distribution mode
  $d{MODE} = $utils->param_choice($q, 'dist', 'oops', 'zoops', 'anr');

  # get the motif width bounds
  $d{MINW} = $utils->param_int($q, 'minw', 'minimum width', $MINW, $MAXW, 6);
  $d{MAXW} = $utils->param_int($q, 'maxw', 'maximum width', $MINW, $MAXW, 50);
  if ($d{MINW} > $d{MAXW}) {
    $utils->whine("The minimum width (" . $d{MINW} . ") must be less than ".
      "or equal to the maximum width (" . $d{MAXW} . ").");
  }

  # get the motif count bound
  $d{NMOTIFS} = $utils->param_int($q, 'nmotifs', 'maximum motifs', 1, undef, 3);

  # get the optional description
  $d{DESCRIPTION} = $utils->param_require($q, 'description');

  # check for optional site bounds
  unless ($d{MODE} eq 'oops') {
    if ($utils->param_bool($q, 'minsites_enable')) {
      $d{MINSITES} = $utils->param_int($q, 'minsites', 
        'minimum sites', $MINSITES, $MAXSITES, 2);
    }
    if ($utils->param_bool($q, 'maxsites_enable')) {
      $d{MAXSITES} = $utils->param_int($q, 'maxsites', 
        'maximum sites', $MINSITES, $MAXSITES, 600);
    }
    if (defined($d{MINSITES}) && defined($d{MAXSITES}) && 
      $d{MINSITES} > $d{MAXSITES}) {
      $utils->whine("The minimum motif sites (" . $d{MINSITES} . ") must be ".
        "less than or equal to the maximum motif sites (" . $d{MAXSITES} . ").");
    }
  }

  # check for optional negative sequences
  if ($utils->param_bool($q, 'discr')) {
    $utils->whine("Any number of repetitions not allowed ".
              "for discriminative motif discovery") if($d{MODE} eq "anr");
    # get the negative sequences
    $use_pasted = $utils->param_bool($q, 'use_discr_pasted');
    ($d{NEGS_DATA}, undef, $d{NEGS_COUNT}, $d{NEGS_MIN}, 
      $d{NEGS_MAX}, $d{NEGS_AVG}, $d{NEGS_TOTAL}) = 
    $utils->get_sequence_data(scalar $q->param('discr_pasted_sequences'),
      scalar $q->param('discr_sequences'), ALPHA => $alpha, 
      MAX => $MAXDATASET*4, NAME => "negative dataset", PASTE => $use_pasted);
    # get the negative sequences name
    $name = 'negative_sequences';
    $d{NEGS_ORIG_NAME} = ($use_pasted ? $name : fileparse($q->param('discr_sequences')));
    $d{NEGS_NAME} = get_safe_name($d{SEQS_ORIG_NAME}, $name, 2);
  }

  # check for optional background Markov model
  if ($q->param('bfile')) {
    my $file = $q->upload('bfile');
    $d{BFILE_DATA} = do {local $/; <$file>};
    $d{BFILE_DATA} =~ s/\r\n/\n/g; # Windows -> UNIX eol
    $d{BFILE_DATA} =~ s/\r/\n/g; # MacOS -> UNIX eol
    $d{BFILE_NAME} = get_safe_file_name(
      scalar $q->param('bfile'), 'uploaded_background', 2);
  }

  # check for DNA options
  $d{POSONLY} = $utils->param_bool($q, 'norc');
  $d{PAL} = $utils->param_bool($q, 'pal');
  $d{SHUFFLE} = $shuffle;

  # get the email
  $d{EMAIL} = $utils->param_email($q);
  
  # set alpha
  $d{ALPHA} = lc($alpha);

  return \%d;
}

#
# make the arguments list
#
sub make_arguments {
  $logger->trace("call make_arguments") if $logger;
  my ($data) = @_;
  my @args = ('-alpha', $data->{ALPHA}, '-mod', $data->{MODE}, 
    '-nmotifs', $data->{NMOTIFS}, '-minw', $data->{MINW}, 
    '-maxw', $data->{MAXW});
  push(@args, '-minsites', $data->{MINSITES}) if (defined($data->{MINSITES}));
  push(@args, '-maxsites', $data->{MAXSITES}) if (defined($data->{MAXSITES}));
  push(@args, '-bfile', $data->{BFILE_NAME}) if (defined($data->{BFILE_NAME}));
  push(@args, '-neg', $data->{NEGS_NAME}) if (defined($data->{NEGS_NAME}));
  push(@args, '-norevcomp') if ($data->{POSONLY});
  push(@args, '-pal') if ($data->{PAL});
  push(@args, $data->{SEQS_NAME});

  $logger->info(join(' ', @args)) if $logger;
  return @args;
}

#
# make the verification message in HTML
#
sub make_verification {
  $logger->trace("call make_verification") if $logger;
  my ($data) = @_;

  my %motif_occur = (zoops => 'Zero or one per sequence', 
    oops => 'One per sequence', anr => 'Any number of repetitions');

  #open the template
  my $template = HTML::Template->new(filename => 'meme_verify.tmpl');

  #fill in parameters
  $template->param(description => $data->{DESCRIPTION});
  $template->param(motif_occur => $motif_occur{$data->{MODE}});
  $template->param(nmotifs => $data->{NMOTIFS});
  $template->param(minsites => $data->{MINSITES});
  $template->param(maxsites => $data->{MAXSITES});
  $template->param(minw => $data->{MINW});
  $template->param(maxw => $data->{MAXW});
  $template->param(alpha => $data->{ALPHA});
  $template->param(posonly => $data->{POSONLY});
  $template->param(pal => $data->{PAL});
  $template->param(shuffle => $data->{SHUFFLE});
  $template->param(bfile_name => $data->{BFILE_NAME});

  $template->param(seqs_name => $data->{SEQS_NAME});
  $template->param(seqs_count => $data->{SEQS_COUNT});
  $template->param(seqs_min => $data->{SEQS_MIN});
  $template->param(seqs_max => $data->{SEQS_MAX});
  $template->param(seqs_avg => $data->{SEQS_AVG});
  $template->param(seqs_total => $data->{SEQS_TOTAL});

  if ($data->{NEGS_NAME}) {
    $template->param(negs_name => $data->{NEGS_NAME});
    $template->param(negs_count => $data->{NEGS_COUNT});
    $template->param(negs_min => $data->{NEGS_MIN});
    $template->param(negs_max => $data->{NEGS_MAX});
    $template->param(negs_avg => $data->{NEGS_AVG});
    $template->param(negs_total => $data->{NEGS_TOTAL});
  }
  return $template->output;
}

#
# Submit job to webservice via OPAL
#
sub submit_to_opal {
  $logger->trace("call submit_to_opal") if $logger;
  my ($utils, $q, $data) = @_;

  # make the verification form and email message
  my $verify = &make_verification($data);

  my $service = OpalServices->new(service_url => $MEME_SERVICE_URL);

  # start OPAL requst
  my $req = JobInputType->new();
  $req->setArgs(join(' ', &make_arguments($data)));

  #
  # create list of OPAL file objects
  #
  my @infilelist = ();
  # Sequence file
  push(@infilelist, InputFileType->new($data->{SEQS_NAME}, $data->{SEQS_DATA}));
  # Background file
  if ($data->{BFILE_NAME}) {
    push(@infilelist, InputFileType->new($data->{BFILE_NAME}, $data->{BFILE_DATA}));
  }
  # PSP negative set file
  if ($data->{NEGS_NAME}) {
    push(@infilelist, InputFileType->new($data->{NEGS_NAME}, $data->{NEGS_DATA}));
  }
  # Description file
  if ($data->{DESCRIPTION} && $data->{DESCRIPTION} =~ m/\S/) {
    push(@infilelist, InputFileType->new("description", $data->{DESCRIPTION}));
  }
  # Email address file
  push(@infilelist, InputFileType->new("address_file", $data->{EMAIL}));
  # Submit time file
  push(@infilelist, InputFileType->new("submit_time_file", loggable_date()));

  # Add file objects to request
  $req->setInputFile(@infilelist);

  # output HTTP header
  print $q->header;

  # Submit the request to OPAL
  $logger->trace("Launching MEME Job") if $logger;
  my $result = $service->launchJob($req);

  $utils->verify_opal_job($result, $data->{EMAIL}, $HELP_EMAIL, $verify);
}
