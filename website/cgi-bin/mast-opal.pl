#!@WHICHPERL@
##
## $Id$
## $Log$
## $Rev$
##

use lib qw(@PERLLIBDIR@);
use Globals;
use Validation;
use CGI qw/:standard/;          # use the CGI package
use SOAP::Lite;
use MIME::Base64;
use OpalServices;
use OpalTypes;

# get the directories using the new installation scheme
$meme_dir = "@MEME_DIR@";		# installed directory
$logs = "$meme_dir/LOGS";
$bin = "$meme_dir/bin";
$service_url = "@OPAL@/MAST_@S_VERSION@";	
$email_contact = "meme\@nbcr.net";

# no errors yet
$nerrors = 0;

# set working directory to LOGS directory
chdir($logs) || &whine("Can't cd to $logs");

# retrieve the fields from the form
$address = param('address');
$subject = param('subject');
$subject =~ s/'/"/g;		# prevent problems with single quotes in subject
@database = split(/ +/, param('database'));
$upload_db_name = param('upload_db');
$dna = param('dna');
$use_seq_p = param('use_seq_p');
$ev = param('ev');
$use_seq_comp = param('use_seq_comp');
$motif_file_name = param('motifs');	# name and file handle of motif file
$inline_name = param('inline_name');
$inline_motifs = param('inline_motifs');
($strands, $strands_text) = split(/,/, param('strands'));
$mev = param('mev');

#
# check the user input
#

# check that valid email address was provided
&check_address;

#
# create file containing motifs
#
$motif_file = "mast.motifs.$$";
open(MOTIFS, ">$motif_file") || &whine("Can't open file $motif_file: $!");
if ($inline_motifs) {				# process inline motifs
  $_ = $inline_motifs;
  s/\r\n/\n/g;					# Windows -> UNIX eol
  s/\r/\n/g;					# MacOS -> UNIX eol
  print MOTIFS $_;
  $motif_file_name = $inline_name;
} else {					# process uploaded motifs
  while (<$motif_file_name>) {
    s/\r\n/\n/g;				# Windows -> UNIX eol
    s/\r/\n/g;					# MacOS -> UNIX eol
    print MOTIFS $_;
  }
}
close (MOTIFS);
chmod 0777, $motif_file;

#
# check that motif file was found and not empty
#
$_ = `wc $motif_file`;
($lines) = /\s+(\S+).*/;
if ($lines == 0) {
  &whine("Your motif file $motif_file_name was not found or was empty.
    Please check its name and retry.");
} else {
  $motifs_found = 1;
}

#
# convert the meme file to log-odds format and get the sequence alphabet
#
$lo_file = "mast.logodds.$$";
if ($motifs_found) {
  $_ = `csh $bin/make_logodds $motif_file $lo_file 2>&1`;
  # check that conversion succeeded
  @words = split();
  $size = @words;
  if ($size >= 1 && $size <= 2) { 
    $alphabet = $words[0];
  } else {
    &whine("@words");
    $motifs_found = 0;
  }
}

#
# check that there are log-odds matrices
#
if ($motifs_found) {
  open (LOGODDS, $lo_file);
  $nmatrices = 0;
  $total_cols = 0;
  # read the logodds matrices one at a time
  while (<LOGODDS>) {
    $nmatrices++;
    ($w, @rest) = $_;
    $total_cols += $w;
    for ($i=0; $i<$w; $i++) { <LOGODDS>; }
  }
  close (LOGODDS);
  # make sure at least one motif was found
  if ($nmatrices == 0) {
    &whine("Your motif file was not in the correct format.");
  }
}

#
# get the uploaded sequences if there are any
#
if ($upload_db_name eq "") {		# no uploaded sequences
  $db_type = "local";
  $db_descr = "";
  $seqs = "";
  if ($database[0] eq "none") {
    &whine("You must specify a MAST database or a database to upload.<BR>
	Please go back and specify one.");
  }
} else {
  $db_type = "uploaded";		# upload sequences
  @seqs = <$upload_db_name>;
  #$seqs = join "", @seqs;
  # replace OS-dependent EOL stuff; create a single string
  # and count the characters in the sequences
  $seqs = "";
  $total = 0;
  $letters = "";
  $nseqs = 0;
  foreach $_ (@seqs) {
    s/\r\n/\n/g;		# Windows -> UNIX eol
    s/\r/\n/g;			# MacOS -> UNIX eol
    $seqs .= $_;		# save seqs in string
    if (/^>/) { $nseqs++; next;}# skip header lines
    s/\s*//g;			# remove all whitespace
    tr/a-z/A-Z/;		# make letters upper case
    $total += length($_);	# get length
    $letters .= $_;		# save letters for checking alphabet
  }
  if ($total > $MAX_UPLOAD_SIZE) { 
    &whine("Your uploaded sequence file is too large ($total characters).  Please limit it to $MAX_UPLOAD_SIZE characters.<BR>\n"); 
  } elsif ($total == 0) {
    &whine("Your uploaded sequence file ($upload_db_name) appears to be empty.<BR>\n");
  }
  # get the sequence alphabet
  $upload_alphabet = get_alph($letters);
  # set up the database names
  $database[0] = $upload_db_name;
  if ($upload_alphabet eq "DNA") { 
    $database[1] = "none";
    $database[2] = $upload_db_name;
    $database[3] = "dna_search_ok";		# allow DNA search
  } else {
    $database[1] = $upload_db_name;
    $database[2] = "none";
  }
  $db_descr = "  <LI>Database type: <B>$upload_alphabet</B>
  <LI>Database sequences: <B>$nseqs</B>
  <LI>Database size: <B>$total</B>";
}

# Check that the alphabet is known and choose the appropriate database.
# The actual name of the database file is in positions 1 (peptide)
# or 2 (nucleotide) of $database.
# If no such type exists, that name is "none".
if ($alphabet) { 
  chop($_ = `$bin/alphtype $alphabet 2>&1`);
  if ($_ eq "DNA" || ($_ eq "PROTEIN" && $dna)) {	# nucleotide alphabet
    if ($_ eq "DNA") { $dna = "";}	# avoid common bug
    $alph = "DNA";
    $db = $database[2];
  } elsif ($_ eq "PROTEIN") {		# peptide alphabet
    $db = $database[1];
    $alph = "PROTEIN";
    $strands = $strands_text = "";	# disallow strands if DB is peptide
  } else {				# unknown alphabet
    &whine($_);
  }
  # make sure right flavor of database exists
  if ($db eq "none") {
    if ($db_type eq "uploaded") {
      &whine("The uploaded database $database[0] seems to be $upload_alphabet but your motifs are $alph.");
    } elsif ($database[0] ne "none") {
      &whine("There is no $alph version of $database[0].");
    }
  }
}
if ($db_type eq "uploaded") { $db = "uploaded_db"; }
    
#
# create a message file and submit to the client if form is ok
#
if ($nerrors == 0) {
  if (!$debug) {
    &submit;
  }
}

#
# delete all scratch files
#
if ($motif_file) {unlink $motif_file}
if ($lo_file) {unlink $lo_file}		# delete the logodds file

#
# finish the form
#
if ($nerrors) {
  if ($nerrors == 1) {
    $tobe = "was";
    $booboo = "error";
    $pronoun = "it";
  } else {
    $tobe = "were";
    $booboo = "errors";
    $pronoun = "them";
  }
  print "</B></OL>
  <B>There $tobe $nerrors $booboo on the form.
  Please correct $pronoun and try again.</B>";
}

#
# finish the form
#
print "<HR>\n</BODY>\n</HTML>";

exit(0);

##############################
# subroutines		     #
##############################

#
# print an error message, bump the error count and continue
#
sub whine
{
  if ($nerrors == 0) {
    &printheaders;
    print "
      <H1>Error Report:</H1>
      <HR>
      <OL>
      <B>
    ";
  }
  print "<LI><B>@_<B>\n";
  $nerrors++;
}

#
# send the headers for a response
#
sub printheaders {
print <<END;
Content-type: text/html

<HTML>
  <TITLE> MAST - Verification </TITLE>
  <BODY BACKGROUND=\"../images/bkg.jpg\">
  <HR>
END
}

#
# Check to see whether the email address is valid.
#
sub check_address
{
  if (!$address) {
    &whine("
      You must include a return e-mail address to receive your results.<BR>
      Please go back and include one.
    ");
  } else {
    $status = valid_address($address);
    if ($status == 0) {
      &whine("
        There is an error in your return email address:<BR>
        &nbsp&nbsp&nbsp&nbsp <TT>$address</TT><BR>
        It is possible that your email address is correct, in which case
        the problem may be that your host is behind a firewall and
        is consequently not found by the nslookup routines.  Consult with
        your systems people to see if you have an nslookup-visible email
        address.  If none is available, please send email to <BR>
        &nbsp&nbsp&nbsp&nbsp <TT>$email_contact</TT> <BR>
        mentioning this problem.
      ");
    }
  }
}

#
# get the alphabet: DNA or PROTEIN
#
sub get_alph
{
  local ($letters) = @_;                # get arguments

  $_ = $letters;
  $old = length;

  # check against allowed nucleotide letters
  $x = $_;
  $x =~ tr/ABCDGHKMNRSTUVWY//cd;
  $new = length $x;
  if ($old == $new) {
    return("DNA");
  } else {
    # check against allowed protein letters
    $x = $_;
    $x =~ tr/ABCDEFGHIKLMNPQRSTUVWXYZ//cd;
    $new = length $x;
    if ($old == $new) {
      return("PROTEIN");
    } else {
      # get the unknown letters
      $x = $_;
      $x =~ tr/ABCDEFGHIKLMNPQRSTUVWXYZ//d;
      &whine("
        Your sequences contained the following unrecognized letters: $x.
        <BR>
        Please convert your sequences to one of the sequence
        <A HREF=../help_alphabet.html>alphabets</A> which MAST recognizes.
      ");
    }
  }
} # get_alph

sub make_verification
{
  my ($query_url) = @_;

  if ($strands_text) { 			# strands
    $strands_text = 
      "<LI> Treatment of reverse complement strands: <B>$strands_text</B>";
  }
  if ($dna) {					# translate dna
    $translate_dna = 
      "<LI> Searching <B>nucleotide</B> database with <B>protein</B> motifs";
  }
  if ($use_seq_p) { 				# type of motif threshold
    $pvalue_text = "sequence"; 
  } else { 
    $pvalue_text = "motif"; 
  }
  if ($mev) {					# ignore motifs with high E-valu
    ($dummy, $mev_text) = split(/ +/, $mev);
    $mev_text = 
      "<LI> Using only motifs with <I>E</I>-value < <B>$mev_text</B>";
  }
  if ($ev) {					# E-value threshold
    ($dummy, $ev_text) = split(/ +/, $ev);
    $ev_text = 
      "<LI>Displaying sequences with <I>E</I>-value < <B>$ev_text</B>";
  }
  if ($use_seq_comp) {
    $comp_text = 
      "<LI>Adjusting p-values and E-values for <B>sequence composition</B>";
  }

  my $message = "Your job id is: <B> $jobid </B> <BR>
    You can view your job results at: <A HREF=\"$query_url\">$query_url</A> <BR>
    You will also receive a confirming message at your email address:
    <B>$address</B>. <BR>
    <HR>
    <UL>
    <LI> Description: <B>$subject</B>
    <LI> Motif file name: <B>$motif_file_name</B>
    <LI> Number of motifs: <B>$nmatrices</B>
    <LI> Total motif columns: <B>$total_cols</B>
    <LI> Motif alphabet: <B>$alphabet</B>
    <LI> Database to search: <B>$database[0] ($db)</B>
    $db_descr
    $strands_text
    $translate_dna
    $ev_text
    $comp_text
    <LI> Motif display threshold: <B>$pvalue_text</B> <I>p</I>-value < 0.0001
    $mev_text
    </UL>
  ";

  return($message);
} # make_verification

sub send_verification
{
  my ($verify) = @_;

  my $sendmail = "@sendmail@ -t";

  my $content = "To: " . $address . "\n";
  $content .= "From: $email_contact\n";
  $content .= "Reply-to: $email_contact\n";
  $content .= "Subject: MAST Submission Information (job $jobid)\n";
  $content .= "Content-type: text/html\n\n";
  $content .= $verify;

  open(SENDMAIL, "|$sendmail") or &whine("Can't open sendmail.<br>");
  print SENDMAIL $content;
  close SENDMAIL;
} # send_verification

sub submit
{
  $mast = OpalServices->new(service_url => $service_url);

  #
  # create the command
  #
  my $args = "motifs $db";		# generic names
  $args .= " -mf '$motif_file_name' -df '$database[0]'"; 	# real names
  $args .= " $ev $dna $use_seq_p $evt $use_seq_comp $strands $mev"; 
  $args .= " -remcorr";

  #
  # start OPAL request
  #
  $req = JobInputType->new();
  $req->setArgs($args);

  #
  # create list of OPAL file objects
  #
  @infilelist = ();
  # 1) Motif File
  my $inputfilename = $motif_file;
  open INFILE, $inputfilename;
  # perl idiom to slurp an entire file into a scalar
  my $motifs = do {local $/; <INFILE>};
  close INFILE;
  #$inputfile = InputFileType->new($inputfilename, $motifs);
  $inputfile = InputFileType->new("motifs", $motifs);
  push(@infilelist, $inputfile);
  # 2) Uploaded sequence file
  if ($db_type eq "uploaded") {
    #$inputfile2 = InputFileType->new($db_file_name, $seqs);
    $inputfile2 = InputFileType->new($db, $seqs);
    push(@infilelist, $inputfile2);
  }

  # Add file objects to request
  $req->setInputFile(@infilelist);
  # Submit the request to OPAL
  $result = $mast->launchJob($req);

  unless (eval {$result->fault}) {
    $jobid = $result->getJobID();
    $out_url = $result->getBaseURL();

    # make a link to the querystatus.cgi page
    my $query_url = url();
    my $rel_url = url(-relative=>1);
    $rel_url =~ s/\./\\./;
    $query_url =~ s/$rel_url/querystatus.cgi?jobid=$jobid&service=MAST/;

    #print redirect(-uri=>$query_url,-status=>302);
    my $verify = make_verification($query_url);
    &send_verification($verify);
    if ($nerrors == 0) {
      printheaders();
      print $verify;
    }
  } else {
    $code = $result->faultcode;
    $errmsg = $result->faultstring;
    &whine("Your job submission resulted in a fault.<br>  Code: $code<br>  Message: $errmsg<br>");   }
} # submit
