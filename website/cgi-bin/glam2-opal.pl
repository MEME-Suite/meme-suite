#!@WHICHPERL@
##
## $Id:$
##
## $Log:$
## $Rev: $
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
$glam2_dir = "@MEME_DIR@";	# installed directory
$logs = "$glam2_dir/LOGS";	# directory for temp files
$bin = "$glam2_dir/bin";	# directory for executables 
$service_url = "@OPAL@/GLAM2_@S_VERSION@";
$email_contact = "glam2\@imb.uq.edu.au";

# temporary files
$raw_seqs = "glam2_raw_seqs.$$";
$cooked_seqs = "glam2_cooked_seqs.$$";
$fasta_seqs = "glam2_fasta.seqs.$$";
$error_msg = "glam2_error.$$";
$getsize_res = "glam2_getsize.$$";

# limits
$MINSEQS = 2;
$MINCOLS = 2;
$MAXCOLS = 300;
$MINRUNS = 1;
$MAXRUNS = 100;
$MINITER = 1;
$MAXITER = 1000000;
$MINPSEU = 0;

# no errors yet
$nerrors = 0;
$sequences_given = 1;

# change working directory to LOGS
chdir($logs) || &whine("Can't cd to $logs");

# command options
$options = "";
$dna_options = "";

# retrieve the fields from the form
$address = param('address');
$subject = param('subject');
$subject =~ s/[^\w:;-_"()<>%]/ /g;	# remove funny characters
$datafile_name = param('datafile');
$data = param('data');
$min_seqs = param('-z'); $options .= " -z $min_seqs" if $min_seqs;
$min_cols = param('-a'); $options .= " -a $min_cols" if $min_cols;
$max_cols = param('-b'); $options .= " -b $max_cols" if $max_cols;
$ini_cols = param('-w'); $options .= " -w $ini_cols" if $ini_cols;
$nruns = param('-r'); $options .=    " -r $nruns" if $nruns;
$niter = param('-n'); $options .=    " -n $niter" if $niter;
$del_pseu = param('-D'); $options .= " -D $del_pseu" if $del_pseu;
$no_del_pseu = param('-E'); $options .= " -E $no_del_pseu" if $no_del_pseu;
$ins_pseu = param('-I'); $options .= " -I $ins_pseu" if $ins_pseu;
$no_ins_pseu = param('-J'); $options .= " -J $no_ins_pseu" if $no_ins_pseu;
$both_str = param('-2'); $options .= " -2" if $both_str;

$shuffle = param('shuffle'); $shuffle = 0 unless ($shuffle);

# dna switches
$dna_options = "$both_str";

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

# make sure sequence file isn't empty
if ($datafile_name) {
  $_ = `wc $raw_seqs`;
  @tmp = split (' '); 
  if ($tmp[0] == 0) {
    &whine("
      GLAM2 could not read your sequence file or it is empty. <BR>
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
    GLAM2 was unable to read your data. <BR>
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

# get number of sequences
$nseqs = 0;
if ($sequences_given) {
  $_ = `getsize $raw_seqs`;
  @tmp = split (' '); 
  $nseqs = $tmp[0];
}

# Make sure there isn't too much data.
if ($total > $MAXDATASET) {
  &whine("
    The data you have entered contains more than $MAXDATASET characters.  
    GLAM2 cannot process it at this time. <BR>
    Please submit a smaller dataset.
  ");
}

# check that DNA dataset specified if using DNA switches
if (($dna_options =~ /\S/) && !($alphabet eq "dna")) {
  &whine("
    You may not use DNA only options with a protein dataset.<BR>
    Please specify a DNA dataset 
     or 
    make sure that the <I>examine both strands</I> box
    is not checked.
  "); 
}

# check min_seqs
if ($nseqs > 0 && ($min_seqs < $MINSEQS || $min_seqs > $nseqs)) {
  &whine("
     You must specify <I>Minimum number of sequences in the alignment</I> between
     $MINSEQS and the number of sequences in your dataset ($nseqs), inclusive.
  ");
}

# check min/max/intial numbers of columns
if ($min_cols < $MINCOLS || $min_cols > $MAXCOLS) {
  &whine("
     You must specify <I>Minimum number of aligned columns</I> 
     between $MINCOLS and $MAXCOLS, inclusive.
  ");
}
if ($max_cols < $MINCOLS || $max_cols > $MAXCOLS) {
  &whine("
     You must specify <I>Maximum number of aligned columns</I> 
     between $MINCOLS and $MAXCOLS, inclusive.
  ");
}
if ($ini_cols < $MINCOLS || $ini_cols > $MAXCOLS) {
  &whine("
     You must specify <I>Initial number of aligned columns</I> ($ini_cols)
     between $MINCOLS and $MAXCOLS, inclusive.
  ");
}
if ($max_cols < $min_cols) {
  &whine("
     You must specify <I>Minimum number of aligned columns</I> 
     no greater than the <I>Maximum number of aligned columns</I>.
  ");
}
if ($ini_cols < $min_cols || $ini_cols > $max_cols) {
  &whine("
     You must specify <I>Initial number of aligned columns</I> ($ini_cols)
     between
     the <I>Minimum number of aligned columns</I> ($min_cols),
     and the <I>Maximum number of aligned columns</I> ($max_cols), inclusive.
  ");
}

# check number of runs and iterations
if ($nruns < $MINRUNS || $nruns > $MAXRUNS) {
  &whine("
     You must specify <I>Number of alignment runs</I> ($nruns)
     between $MINRUNS and $MAXRUNS, inclusive.
  ");
}
if ($niter < $MINITER || $niter > $MAXITER) {
  &whine("
     You must specify <I>Number of alignment iterations without improvement</I> ($niter)
     between $MINITER and $MAXITER, inclusive.
  ");
}

# check that pseudocounts are OK
if ($del_pseu < $MINPSEU) {
  &whine("
     You must specify <I>Deletion pseudocount</I> ($del_pseu)
     at least $MINPSEU.
  ");
}
if ($no_del_pseu < $MINPSEU) {
  &whine("
     You must specify <I>No-deletion pseudocount</I> ($no_del_pseu)
     at least $MINPSEU.
  ");
}
if ($ins_pseu < $MINPSEU) {
  &whine("
     You must specify <I>Insertion pseudocount</I> ($ins_pseu)
     at least $MINPSEU.
  ");
}

# remove spaces, non-ASCII and single quotes from $datafile_name
$datafile_name = "pasted sequences" unless($datafile_name); 
$datafile_name =~ s/[ \'\x80-\xFF]/\_/g;

# convert alphabet to GLAM2 flag n/p
$alphabet = ($alphabet eq "dna") ? "n" : "p";

#
# Create the file to be sent to the client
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
<TITLE> GLAM2 - Verification </TITLE>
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
	address.  
      ");
    }
  }
} 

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
  # be unchanged if GLAM2 knows the format.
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

  # Use original dataset if GLAM2 recognizes it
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
    &whine("Your dataset appears to be in a format that GLAM2 does not recognize.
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
	<A HREF=../help_alphabet.html>alphabets</A> which GLAM2 recognizes.
      ");
    }
  }
} # get_alph

#
# Submit job to webservice
#
sub submit
{
  $glam2 = OpalServices->new(service_url => $service_url);

  $args = "$options $alphabet sequences";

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

  # Add file objects to request
  $req->setInputFile(@infilelist);

  # Submit the request to OPAL
  $result = $glam2->launchJob($req);

  unless (eval {$result->fault}) {
    $jobid = $result->getJobID();
    #$out_url = $result->getBaseURL();

    # make a link to the querystatus.cgi page
    my $query_url = url();
    my $rel_url = url(-relative=>1);
    $rel_url =~ s/\./\\./;
    $query_url =~ s/$rel_url/querystatus.cgi?jobid=$jobid&service=GLAM2/;

    #print redirect(-uri=>$query_url,-status=>302);
    &send_verification($query_url);
    &print_verification($query_url) if ($nerrors == 0);
  } else {
    $code = $result->faultcode;
    $errmsg = $result->faultstring;
    &whine("Your job submission resulted in a fault.<br>  Code: $code<br>  Message: $errmsg<br>");
  }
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
  $content .= "Subject: GLAM2 Submission Information (job $jobid)\n";
  $content .= "Content-type: text/plain\n\n";
  $content .= "This is an auto-generated response to your job submission.\n\n";
  $content .= "  Your job id is: $jobid\n";
  $content .= "  You can view your job results at: $query_url\n\n";
  #$content .= "  You can find your job output at: $out_url\n";
  $content .= "Sequence file: $datafile_name\n";
  $content .= "Description: $subject\n";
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
  ";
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
# Print the output file to be sent to the webservice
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
