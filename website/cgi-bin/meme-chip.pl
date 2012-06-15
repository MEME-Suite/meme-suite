#!@WHICHPERL@
# Author: Timothy Bailey
# Modified: Philip Machanick (for ChIP-seq)
##
##

use strict;
use warnings;

use lib qw(@PERLLIBDIR@);

use CGI qw(:standard);
use File::Basename qw(fileparse);
use MIME::Base64;
use Scalar::Util qw(looks_like_number);
use SOAP::Lite;

use CatList qw(open_entries_iterator load_entry DB_ROOT DB_NAME);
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
  $logger = Log::Log4perl->get_logger('meme.cgi.memechip');
  $SIG{__DIE__} = sub {
    return if ($^S);
    $logger->fatal(@_);
    die @_;
  };
}
$logger->trace("Starting meme-chip CGI") if $logger;

# setup constants
$CGI::POST_MAX = 1024 * 1024 * 55; # Limit post to 55MB
$CGI::DISABLE_UPLOADS = 0; # Allow file uploads
my $VERSION = '@S_VERSION@';
my $PROGRAM = "MEMECHIP";
my $BIN_DIR = '@MEME_DIR@/bin';
my $SERVICE_URL = '@OPAL@/MEMECHIP_@S_VERSION@';
my $HELP_EMAIL = '@contact@';
my $MOTIFS_DB_INDEX = '@MEME_DIR@/etc/motif_db.index';

&process_request();
exit(0);

sub process_request {
  $logger->trace("call process_request") if $logger;
  my $q = CGI->new;
  my $utils = new MemeWebUtils($PROGRAM, $BIN_DIR);
  
  unless (defined $q->param('search')) { # display the form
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
  my $template = HTML::Template->new(filename => 'meme-chip.tmpl');

  #fill in parameters
  $template->param(version => $VERSION);
  $template->param(help_email => $HELP_EMAIL);

  #create the parameter for the database selection
  my $first_motif_db = 1; #TRUE;
  my $iter = open_entries_iterator($MOTIFS_DB_INDEX, 0); #load the first category
  my @dbs_param = ();
  while ($iter->load_next()) { #auto closes
    my %row_data = (db_id => $iter->get_index(), 
      db_name => ($iter->get_entry())[DB_NAME],
      selected => $first_motif_db);
    push(@dbs_param, \%row_data);
    $first_motif_db = 0; #FALSE;
  }
  $template->param(dbs => \@dbs_param);

  if ($utils->has_errors()) {
    #finish off the errors
    $utils->print_tailers();
  } else {
    #output the html
    print $q->header, $template->output;
  }
}

#
# check the parameters and whine if any are bad
#
sub check_parameters {
  $logger->trace("call check_parameters") if $logger;
  my ($utils, $q) = @_;
  my %d = ();
  # get the input sequences
  my $seqsfh = $q->upload('sequences');
  my $pasted = $utils->param_bool($q, 'use_pasted');
  ($d{SEQ_DATA}, undef, $d{SEQ_COUNT}, $d{SEQ_MIN}, 
    $d{SEQ_MAX}, $d{SEQ_AVG}, $d{SEQ_TOTAL}) = 
      $utils->get_sequence_data(
        $q->param('pasted_sequences'), $seqsfh, 
        PASTE => $pasted, ALPHA => 'DNA');
  # get the input sequences name
  my $name = 'sequences';
  $d{SEQS_ORIG_NAME} = ($pasted ? $name : fileparse($q->param('sequences')));
  $d{SEQS_NAME} = get_safe_name($d{SEQS_ORIG_NAME}, $name, 2);
  # get the motifs
  ($d{DBMOT_NAME}, $d{DBMOT_DBS}, $d{UPMOT_ORIG_NAME}, $d{UPMOT_NAME}, 
    $d{UPMOT_DATA}, undef, $d{UPMOT_COUNT}, $d{UPMOT_COLS}) = 
      $utils->param_motif_db($q, ALPHA => 'DNA');
  # get the email address
  $d{EMAIL} = $utils->param_email($q);
  # get the description
  $d{DESCRIPTION} = $q->param('description');

  # Advanced options
  $d{NORC} = $utils->param_bool($q, 'norc');

  # check for optional background Markov model
  if ($q->param('upload_bfile')) {
    my $file = $q->upload('upload_bfile');
    $d{BFILE_DATA} = do {local $/; <$file>};
    $d{BFILE_DATA} =~ s/\r\n/\n/g; # Windows -> UNIX eol
    $d{BFILE_DATA} =~ s/\r/\n/g; # MacOS -> UNIX eol
    $d{BFILE_ORIG_NAME} = fileparse($q->param('upload_bfile'));
    $d{BFILE_NAME} = get_safe_name($d{BFILE_ORIG_NAME}, 'uploaded_background', 2);
  }

  # MEME Specific Options
  # get the motif distribution mode
#  $d{MODE} = $utils->param_choice($q, 'dist', 'oops', 'zoops', 'anr');

  # get the motif width bounds
#  $d{MINW} = $utils->param_int($q, 'minw', 'minimum width', $MINW, $MAXW, 6);
#  $d{MAXW} = $utils->param_int($q, 'maxw', 'maximum width', $MINW, $MAXW, 50);
#  if ($d{MINW} > $d{MAXW}) {
#    $utils->whine("The minimum width (" . $d{MINW} . ") must be less than ".
#      "or equal to the maximum width (" . $d{MAXW} . ").");
#  }

  # get the motif count bound
#  $d{NMOTIFS} = $utils->param_int($q, 'nmotifs', 'maximum motifs', 1, undef, 3);

  # check for optional site bounds
#  $d{MINSITES} = $utils->param_int($q, 'minsites', 'minimum sites', $MINSITES, $MAXSITES);
#  $d{MAXSITES} = $utils->param_int($q, 'maxsites', 'maximum sites', $MINSITES, $MAXSITES);
#  if (defined($d{MINSITES}) && defined($d{MAXSITES}) && $d{MINSITES} > $d{MAXSITES}) {
#    $utils->whine("The minimum sites (" . $d{MINSITES} . ") must be less than ".
#      "or equal to the maximum sites (" . $d{MAXSITES} . ").");
#  }

  # check for options
#  $d{PAL} = $utils->param_bool($q, 'pal');

  return \%d;
}

#
# make the arguments list
#
sub make_arguments {
  $logger->trace("call make_arguments") if $logger;
  my ($data) = @_;
  my @args = ();

  push(@args, '-norc') if ($data->{NORC});
  push(@args, '-bfile', $data->{BFILE_NAME}) if (defined($data->{BFILE_NAME}));
  push(@args, '-upmotif', $data->{UPMOT_NAME}) if (defined($data->{UPMOT_NAME}));
  # meme options
  push(@args, '-meme-mod', $data->{MODE}) if (defined($data->{MODE}));
  push(@args, '-meme-minw', $data->{MINW}) if (defined($data->{MINW}));
  push(@args, '-meme-maxw', $data->{MAXW}) if (defined($data->{MAXW}));
  push(@args, '-meme-nmotifs', $data->{NMOTIFS}) if (defined($data->{NMOTIFS}));
  push(@args, '-meme-minsites', $data->{MINSITES}) if (defined($data->{MINSITES}));
  push(@args, '-meme-maxsites', $data->{MAXSITES}) if (defined($data->{MAXSITES}));
  push(@args, '-meme-pal') if ($data->{PAL});
  # sequences and motif dbs
  push(@args, $data->{SEQS_NAME}, $data->{DBMOT_DBS});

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
  my $template = HTML::Template->new(filename => 'meme-chip_verify.tmpl');

  #fill in general parameters
  $template->param(norc => $data->{NORC});
  $template->param(bfile_orig_name => $data->{BFILE_ORIG_NAME});
  $template->param(description => $data->{DESCRIPTION});
  # sequence information:
  $template->param(seqs_orig_name => $data->{SEQS_ORIG_NAME});
  $template->param(seqs_name => $data->{SEQS_NAME});
  $template->param(seqs_count => $data->{SEQS_COUNT});
  $template->param(seqs_min => $data->{SEQS_MIN});
  $template->param(seqs_max => $data->{SEQS_MAX});
  $template->param(seqs_avg => $data->{SEQS_AVG});
  $template->param(seqs_total => $data->{SEQS_TOTAL});
  # motif database information
  $template->param(dbmot_name => $data->{DBMOT_NAME});
  # uploaded motif information
  $template->param(upmot_orig_name => $data->{UPMOT_ORIG_NAME});
  $template->param(upmot_name => $data->{UPMOT_NAME});
  $template->param(upmot_count => $data->{UPMOT_COUNT});
  $template->param(upmot_cols => $data->{UPMOT_COLS});
  #fill in MEME specific parameters
  $template->param(motif_occur => $motif_occur{$data->{MODE}}) if ($data->{MODE});
  $template->param(nmotifs => $data->{NMOTIFS});
  $template->param(minsites => $data->{MINSITES});
  $template->param(maxsites => $data->{MAXSITES});
  $template->param(minw => $data->{MINW});
  $template->param(maxw => $data->{MAXW});
  $template->param(pal => $data->{PAL});


  return $template->output;
}

#
# Submit job to webservice via OPAL
#
sub submit_to_opal
{
  $logger->trace("call submit_to_opal") if $logger;
  my ($utils, $q, $data) = @_;

  # make the verification form and email message
  my $verify = &make_verification($data);

  my $service = OpalServices->new(service_url => $SERVICE_URL);

  # start OPAL requst
  my $req = JobInputType->new();
  $req->setArgs(join(' ', &make_arguments($data)));

  # create list of OPAL file objects
  my @infilelist = ();
  # Sequence file
  push(@infilelist, InputFileType->new($data->{SEQS_NAME}, $data->{SEQS_DATA}));
  # Uploaded Motifs
  if ($data->{UPMOT_NAME}) {
    die("Missing upmot data") unless defined($data->{UPMOT_DATA});
    push(@infilelist, InputFileType->new($data->{UPMOT_NAME}, $data->{UPMOT_DATA}));
  }
  # Background file
  if ($data->{BFILE_NAME}) {
    die("Missing bfile data") unless defined($data->{BFILE_DATA});
    push(@infilelist, InputFileType->new($data->{BFILE_NAME}, $data->{BFILE_DATA}));
  }
  # Description file
  if ($data->{DESCRIPTION} =~ m/\S/) {
    push(@infilelist, InputFileType->new("description", $data->{DESCRIPTION}));
  }
  # Email address file (for logging purposes only)
  push(@infilelist, InputFileType->new("address_file", $data->{EMAIL}));
  # Submit time file (for logging purposes only)
  push(@infilelist, InputFileType->new("submit_time_file", loggable_date()));

  # Add file objects to request
  $req->setInputFile(@infilelist);

  # Submit the request to OPAL
  $logger->trace("call launchJob") if $logger;
  my $result = $service->launchJob($req);

  # Give user the verification form and email message
  print $q->header;
  $utils->verify_opal_job($result, $data->{EMAIL}, $HELP_EMAIL, $verify);

} # submit_to_opal
