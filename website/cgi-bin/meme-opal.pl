#!@WHICHPERL@
##
## $Id$
##
## $Log:$
## $Rev$ $Date$ $Author$
## new meme form-submission file which integrates with opal
##
## Revision 1.12  2006/03/07 23:30:19  nadya
## merge branches v3_5_1 and v3_5_2 back to the trunk
##
## Revision 1.11.6.1  2006/02/16 23:22:35  nadya
## update path to show the background image on the page.
##
## Revision 1.11  2006/01/03 06:42:24  tbailey
## Fix use of "min()".
##
## Revision 1.10  2005/12/15 06:27:42  tbailey
## Don't allow more than $MAXSITES sequences in OOPS mode.
## Set maxsites to minimum of number of sequences and $MAXSITES in ZOOPS mode.
##
## Revision 1.9  2005/10/02 01:00:10  nadya
## move meme-client and mast-client names into Globals and use variables instead.
##
## Revision 1.8  2005/09/16 01:44:55  wilfred
## url fixed
##
## Revision 1.7  2005/08/24 05:42:39  nadya
## move variables to Globals
##
## Revision 1.6  2005/08/19 22:59:20  nadya
## move email validation to Validation module from check_address.cgi
##
## Revision 1.5  2005/08/19 01:26:56  nadya
## change check_address to do email address verification.
## all functionality is there. update mast.pl and meme.pl for a new call.
##
## Revision 1.4  2005/08/10 21:02:39  nadya
## mv MAXTIME to Globals module
##
## Revision 1.3  2005/08/10 20:33:24  nadya
## use variable for MAXTIME, set by configure
##
## Revision 1.2  2005/08/07 05:58:26  nadya
## use vairables in Globals for meme locations,
## fix locatio of website.
##
## Revision 1.1.1.1  2005/07/25 23:26:55  nadya
## Importing from meme-3.0.14, and adding configure/make
##
##

#$debug = 1;                     # uncomment to debug this script

use lib qw(@PERLLIBDIR@);
use Globals;
use Validation;
use CGI qw/:standard/;          # use the CGI package
use SOAP::Lite;
use MIME::Base64;
use OpalServices;
use OpalTypes;

# get the directories using the new installation scheme
$meme_dir = "@MEME_DIR@";	# installed directory
$logs = "$meme_dir/LOGS";	# directory for temp files
$bin = "$meme_dir/bin";		# directory for executables 
$service_url = "@OPAL@/MEME_@S_VERSION@";
$email_contact = "meme\@nbcr.net";

# temporary files
$raw_seqs = "meme_raw_seqs.$$";
$cooked_seqs = "meme_cooked_seqs.$$";
$fasta_seqs = "meme_fasta.seqs.$$";
$error_msg = "meme_error.$$";
$getsize_res = "meme_getsize.$$";

# no errors yet
$nerrors = 0;
$sequences_given = 1;

# change working directory to LOGS
chdir($logs) || &whine("Can't cd to $logs");

# retrieve the fields from the form
$address = param('address');
$subject = param('subject');
$subject =~ s/[^\w:;-_"()<>%]/ /g;	# remove funny characters
$datafile_name = param('datafile');
$dist = param('dist');
$nmotifs = param('nmotifs');
$data = param('data');
$minsites = param('minsites');
$maxsites = param('maxsites');
$minw = param('minw');
$maxw = param('maxw');
$bfile_name = param('bfile');
$evt = param('evt');
$shuffle = param('shuffle'); $shuffle = 0 unless ($shuffle);
$pal = param('pal');
$posonly = param('posonly');

# dna switches
$dna_switches = "$pal $posonly";

# check that valid email address was provided
&check_address;

# check that sequence data was provided
if (!$datafile_name && !$data) {
  &whine("
    You haven't entered any sequence data. <BR>
    If you still wish to submit a query, please go back and enter the
    name of a sequence file or the actual sequences.
  ");
  $sequences_given = 0;
}

# don't allow both datafile and data
if ($datafile_name && $data) {
  &whine("
    You may not enter <I>both</I> the name of a sequence file and sequences.<BR>
    If you still wish to submit a query, please go back and erase either
    what you have written in the <I>name of a file</I> field or 
    in the <I>actual sequences</I> field.
  ");
  $sequences_given = 0;
}

#
# create file containing sequences
#

open(SEQS, ">$raw_seqs") || &whine("Can't open file $raw_seqs: $!");
if ($data) {					# process inline data
  $_ = $data;
  s/\r\n/\n/g;                                  # Windows -> UNIX eol
  s/\r/\n/g;                                    # MacOS -> UNIX eol
  print SEQS $_;
} else {					# process uploaded sequences
  while (<$datafile_name>) {
    s/\r\n/\n/g;                                # Windows -> UNIX eol
    s/\r/\n/g;                                  # MacOS -> UNIX eol
    print SEQS $_;
  }
}
print SEQS "\n";				# make sure there is a last nl
close (SEQS);
chmod 0777, $raw_seqs;

# use datafile_name for printing by MEME
$datafile_name = "pasted sequences" unless($datafile_name); 

# make sure sequence file isn't empty
if ($datafile_name) {
  $_ = `wc $raw_seqs`;
  @tmp = split (' '); 
  if ($tmp[0] == 0) {
    &whine("
      MEME could not read your sequence file or it is empty. <BR>
      Make sure the name is correct and that you have read access
      to the file.
    ");
    $sequences_given = 0;
  }
}

# Get information on the sequences
if ($sequences_given) {
  &check_data;
}

# Make sure the data was in FASTA format or got converted correctly. 
if ($nerrors == 0 && $num == 0 ) {
  &whine("
    MEME was unable to read your data. <BR>
    Please check to be sure that your data is 
    <A HREF=../help_format.html> formatted</A> properly.  <BR>
    If you are still having trouble, you can try to convert
    your data to 
    <A 
      HREF=http://dot.imgen.bcm.tmc.edu:9331/seq-util/Help/example_input.html>
    FASTA format</A> using the
    <A HREF=http://dot.imgen.bcm.tmc.edu:9331/seq-util/readseq.html>
    ReadSeq</A> program and then resubmit it.
  ");
}

# Make sure there isn't too much data.
if ($total > $MAXDATASET) {
  &whine("
    The data you have entered contains more than $MAXDATASET characters.  
    MEME cannot process it at this time. <BR>
    Please submit a smaller dataset.
  ");
}

# Make sure there aren't too many sequences in OOPS mode 
# Note: MAXSITES and other globals are in lib/perl/Globals.pm
if ($dist eq "oops" && $num > $MAXSITES) {
  &whine("
    Your dataset must contain no more than $MAXSITES sequences when you specify
    that the motif is <I>distributed</I> one per sequence.
    Please input a dataset with no more than $MAXSITES sequences or chose a
    different motif distribution.
  ");
}

# Set the maximum number of sites in ZOOPS and ANR modes if not specified
if ($dist ne "oops" && !$maxsites) {
  $maxsites = ($num <= $MAXSITES ? $num : $MAXSITES);
}

# check that DNA dataset specified if using DNA switches
if (($dna_switches =~ /\S/) && !($alphabet eq "dna")) {
  &whine("
    You may not use DNA only options with a protein dataset.<BR>
    Please specify a DNA dataset 
     or 
    make sure that the <I>strand</I> and <I>palindromes</I> boxes
    are not checked.
  "); 
}

# check that TCM specified if only one sequence
if (($num == 1) && !($dist eq "tcm")) {
  &whine("
    You must specify <I>Any number of repetitions</I> under the 
    <I>distribution</I> option
    since your dataset contains only one sequence.  Alternatively, you might 
    wish to break your sequence into several sequences.
  ");
}

# check that number of motifs is OK
if ($nmotifs < 1 || $nmotifs > $MAXMOTIFS) {
  &whine("
     You must specify <I> number of motifs</I> between 1 and $MAXMOTIFS,
     inclusive.
  ");
}

# check that number of sites is OK
&check_nsites($minsites, $maxsites, $dist, $num);

# check that width is OK
&check_width;

# set the revcomp switch
if (!$posonly && $alphabet eq "dna") {
  $revcomp = "-revcomp";
}

# set the number of sites switches
$mins = " -minsites $minsites" if ($minsites);
$maxs = " -maxsites $maxsites" if ($maxsites);

# set the background model file switch
if ($bfile_name) {
  $bf = "-bfile uploaded_bfile";
  $bfile_data = "";
  while (<$bfile_name>) {
    s/\r\n/\n/g;                                # Windows -> UNIX eol
    s/\r/\n/g;                                  # MacOS -> UNIX eol
    $bfile_data .= $_;
  }
  if (! $bfile_data) { whine("The background file '$bfile_name' is empty or non-existent."); }
}

# combine all switches
$switches = "-$alphabet -mod $dist -nmotifs $nmotifs $mins $maxs -minw $minw -maxw $maxw -evt $evt $pal $revcomp $bf -time $MAXTIME -maxsize $MAXDATASET";

# remove spaces, non-ASCII and single quotes from $datafile_name
$datafile_name =~ s/[ \'\x80-\xFF]/\_/g;

#
# Create the file to be sent to the web service
#
&print_file;

#
# submit the job
#
if ($nerrors == 0) {
  if (!$debug) {
    &submit;
  } else {
    &copy_stdout ($fasta_seqs);
  }
}

#
# delete the temporary files
#
unlink $raw_seqs;
unlink $fasta_seqs;
unlink "$cooked_seqs";

#
# print error message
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
  print "</B></OL>\n";
  print "<B>There $tobe $nerrors $booboo on the form.\n";
  print "Please correct $pronoun and try again.</B>\n";
}

#
# finish the form
#

print "
<HR>
</BODY>
</HTML>";

exit(0);


###############################################################################
####		SUBROUTINES:
###############################################################################

#
# send the headers for a response
#
sub printheaders {
print <<END; 
Content-type: text/html

<HTML>
<TITLE> MEME - Verification </TITLE>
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
# check that number of sites is OK
#
sub check_nsites {
  my(
    $minsites, 			# minimum nsites
    $maxsites, 			# maximum nsites
    $dist, 			# type of distribution
    $num			# number of sequences
  ) = @_;

  if ($minsites && $minsites < $MINSITES) {
    whine("You must specify a minimum number of sites >= $MINSITES");
  }
  if ($maxsites && $maxsites > $MAXSITES) {
    whine("You must specify a maximum number of sites <= $MAXSITES");
  }
  if (($minsites && $maxsites) && $minsites > $maxsites) {
    whine(
     "The minimum number of sites is larger than the maximum number of sites");
  }
} # check_nsites

#
# check that width is OK
#
sub check_width
{
  if ($minw < $MINW) {
    whine("The minimum width you specified ($minw) is too small.<BR>")
  }
  if ($maxw > $MAXW) {
    whine("The maximum width you specified ($maxw) is too large.<BR>")
  }
  if ($minw > $maxw) {
    whine("The minimum width you specified ($minw) is larger than the
	maximum width you specified ($maxw).<BR>")
  }
} # check_width

#
# Check to see whether the data are valid.
#
sub check_data
{
  # Convert the data to FASTA format.
  $status = system 
    ("$bin/readseq -a -f=8 $raw_seqs 1>$cooked_seqs 2>$error_msg");
  $error = `cat $error_msg`; unlink "$error_msg";
  if ($status) {
    &whine("An error occurred when the READSEQ program attempted to convert
      your dataset to FASTA format.<BR>
      READSEQ returned: $error
    ");
   return(1);
  }

  # Run the 'getsize' program to get information on the sequence data. 
  $status = system 
    ("$bin/getsize $raw_seqs 1>$getsize_res 2>$error_msg");
  unlink $error_msg;
  chop($getsize1 = `cat $getsize_res`); unlink $getsize_res;
  ($num, $min, $max, $ave, $total, $letters) = split (' ', "$getsize1");

  # Run the 'getsize' program to get information on converted data; will
  # be unchanged if MEME knows the format.
  $status = system 
    ("$bin/getsize -nd $cooked_seqs 1>$getsize_res 2>$error_msg");
  $error = `cat $error_msg`; unlink $error_msg;
  if ($error || $status) {
    &whine("After converting to FASTA format using the READSEQ program,
      the following errors in your dataset were detected:<BR>$error
      <BR>Make sure all your sequences are in the same format since READSEQ
      assumes that all sequences are in the same format as the first sequence.
    ");
    unlink $getsize_res;
    return(1);
  }
  chop($getsize2 = `cat $getsize_res`); unlink $getsize_res;
  ($num, $min, $max, $ave, $total, $letters) = split (' ', "$getsize2");

  # Use original dataset if MEME recognizes it
  if ($getsize1 eq $getsize2) {
    #print "<P>Using original dataset<P>";
    $error = `cp $raw_seqs $cooked_seqs`;
    if ($error ne "") {
      &whine("An error occurred while trying to copy your data.<BR>
        cp returned: $error
      ");
    }
  }

  # check for problem reading the dataset
  if ($num <= 0) {
    &whine("Your dataset appears to be in a format that MEME does not recognize.
      <BR> Please check to be sure that your data is 
      <A HREF=../help_format.html> formatted</A> properly.
    ");
    &copy_stdout ("$raw_seqs");
  }

  # check for bad sequences
  if ($num > 0 && $min == 0) {
    &whine("Your dataset appears to contain one or more zero-length sequences.
      <BR> Please check to be sure that your data is 
      <A HREF=../help_format.html> formatted</A> properly.
    ");
  }

  # get the alphabet used in the sequences
  $alphabet = get_alph($letters);
} # check_data

#
# get the alphabet: DNA or PROTEIN
#
sub get_alph 
{
  local ($letters) = @_;		# get arguments

  $_ = $letters;
  $old = length; 

  # check against allowed dna letters
  $x = $_;
  $x =~ tr/ABCDGHKMNRSTUVWY*-//cd;
  $new = length $x;
  if ($old == $new) {
    "dna";
  } else {
    # check against allowed protein letters
    $x = $_;
    $x =~ tr/ABCDEFGHIKLMNPQRSTUVWXYZ*-//cd;
    $new = length $x;
    if ($old == $new) {
      "protein";
    } else {
      # get the unknown letters
      $x = $_;
      $x =~ tr/ABCDEFGHIKLMNPQRSTUVWXYZ*-//d;
      &whine("
	Your sequences contained the following unrecognized letters: $x.
	<BR>
	Please convert your sequences to one of the sequence
	<A HREF=../help_alphabet.html>alphabets</A> which MEME recognizes.
      ");
    }
  }
} # get_alph

#
# Submit job to meme webservice
#
sub submit
{
  $meme = OpalServices->new(service_url => $service_url);
  $args = "sequences ".$switches." -oc . -nostatus -sf ".$datafile_name;

  #
  # start OPAL requst
  #
  $req = JobInputType->new();
  $req->setArgs($args);

  #
  # create list of OPAL file objects
  #
  @infilelist = ();
  # 1) Sequence file
  open INFILE, $fasta_seqs;
  # perl idiom to slurp an entire file into a scalar
  my $myinfile = do {local $/; <INFILE>};
  close INFILE;
  $inputfile = InputFileType->new("sequences",$myinfile);
  push(@infilelist,$inputfile);
  # 2) Background file
  if ($bfile_name) {
    $inputfile2 = InputFileType->new("uploaded_bfile",$bfile_data);
    push(@infilelist,$inputfile2);
  }

  # Add file objects to request
  $req->setInputFile(@infilelist);

  # Submit the request to OPAL
  $result = $meme->launchJob($req);

  unless (eval {$result->fault}) {
    $jobid = $result->getJobID();
    #$out_url = $result->getBaseURL();
    # make a link to the querystatus.cgi page
    my $query_url = url();
    my $rel_url = url(-relative=>1);
    $rel_url =~ s/\./\\./;
    $query_url =~ s/$rel_url/querystatus.cgi?jobid=$jobid&service=MEME/;
    #print redirect(-uri=>$query_url,-status=>302);
    &send_verification($query_url);
    &print_verification($query_url) if ($nerrors == 0);
  } else {
    $code = $result->faultcode;
    $errmsg = $result->faultstring;
    &whine("Your job submission resulted in a fault.<br>  Code: $code<br>  Message: $errmsg<br>");
  }
  # print the message if debug
  if ($debug) {&copy_stdout ("msg.$$");}
} # submit

#
# send the verification form by email
#
sub send_verification
{
  my ($query_url) = @_;

  my $sendmail = "@sendmail@ -t";
  my $content = "To: " . $address . "\n";
  $content .= "From: $email_contact\n";
  $content .= "Reply-to: $email_contact\n";
  $content .= "Subject: MEME Submission Information (job $jobid)\n";
  $content .= "Content-type: text/plain\n\n";
  $content .= "This is an auto-generated response to your job submission.\n\n";
  $content .= "  Your job id is: $jobid\n";
  $content .= "  You can view your job results at: $query_url\n\n";
  #$content .= "  You can find your job output at: $out_url\n";
  $content .= "Sequence file: $datafile_name\n";
  $content .= "Description: $subject\n";
  $content .= "Distribution of motif occurrences:\n";
  if($dist eq "oops") {
    $content .= "One per sequence.\n";
  } elsif ($dist eq "zoops") {
    $content .= "Zero or one per sequence.\n";
  } else {
    $content .= "Any number of repetitions.\n";
  }
  $content .= "Number of different motifs: $nmotifs\n";
  $content .= "Minimum number of sites: $minsites\n";
  $content .= "Maximum number of sites: $maxsites\n";
  $content .= "Minimum motif width: $minw\n";
  $content .= "Maximum motif width: $maxw\n";
  if ($posonly) {
    $content .= "Searching given strand only\n";
  }
  if ($pal) {
    $content .= "Looking for palindromes only\n";
  }
  if ($shuffle) {
    $content .= "Shuffling letters in input sequences.\n";
  }
  if ($bfile) {
    $content .= "Background model file: $bfile\n";
  }
  $content .= "Statistics on your dataset:
    Type of sequence                    $alphabet
    Number of sequences                 $num
    Shortest sequence (residues)        $min
    Longest sequence (residues)         $max
    Average sequence length (residues)  $ave
    Total dataset size (residues)       $total";

  open(SENDMAIL, "|$sendmail") or &whine("Can't open sendmail.<br>");
  print SENDMAIL $content;
  close SENDMAIL;
} # send_verification

#
# print the verification message in HTML
#
sub print_verification
{
  my ($query_url) = @_;
  my $content = "Your job id is: <B> $jobid </B> <BR>
    You can view your job results at: <A HREF=\"$query_url\">$query_url</A> <BR>
    You will also receive a confirming message at your email address: 
    <B>$address</B>. <BR> 
    <HR>
    <UL>
    <LI> Sequence file:<B> $datafile_name </B>
    <LI> Description:<B> $subject </B>
    <LI> Distribution of motif occurrences:<B>
  ";
  if ($dist eq "oops") {
    $content .= "One per sequence</B>\n";
  } elsif ($dist eq "zoops") {
    $content .= "Zero or one per sequence</B>\n";
  } else {
    $content .= "Any number of repetitions</B>\n";
  }
  $content .= "
    <LI> Number of different motifs:<B> $nmotifs </B>
    <LI> Minimum number of sites:<B> $minsites </B>
    <LI> Maximum number of sites:<B> $maxsites </B>
    <LI> Minimum motif width:<B> $minw </B>
    <LI> Maximum motif width:<B> $maxw </B>
  ";
  if ($posonly) {
    $content .= "<LI> Searching given strand only";
  }
  if ($pal) {
    $content .= "<LI> Looking for palindromes only";
  }
  if ($shuffle) {
    $content .= "<LI> Shuffling letters in input sequences.";
  }
  if ($bfile) {
    $content .= "<LI> Background model file: $bfile";
  }
  $content .= "
    <LI> Statistics on your dataset:
      <TABLE BORDER>
	<TR> <TD> type of sequence <TH ALIGN=RIGHT> $alphabet
	<TR> <TD> number of sequences <TH ALIGN=RIGHT> $num
	<TR> <TD> shortest sequence (residues) <TH ALIGN=RIGHT> $min
	<TR> <TD> longest sequence (residues) <TH ALIGN=RIGHT> $max
	<TR> <TD> average sequence length (residues) <TH ALIGN=RIGHT> $ave
	<TR> <TD> total dataset size (residues) <TH ALIGN=RIGHT> $total
      </TABLE>
    </UL>
  ";
  &printheaders;
  print $content;
} # print_verification

#
# Print the output file to be sent to the web service.
#
sub print_file
{
  # Touch the file
  open(outfile, "> $fasta_seqs") || whine("Can't open $fasta_seqs"); 
  close (outfile);

  # Then append the sequence data to the message file
  if ($shuffle) {
    $error = `$bin/fasta-shuffle-letters -tod < $cooked_seqs >> $fasta_seqs`;
  } else {
    $error = `cat $cooked_seqs >> $fasta_seqs`;
  }
} # print_file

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
} # whine

#
# copy a file to standard output
#
sub copy_stdout
{
  open (F, "@_");
  print "<PRE>";
  while (<F>) {
    print $_;
  }
  print "</PRE>";
} #copy_stdout
