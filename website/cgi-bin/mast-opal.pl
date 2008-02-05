#!@WHICHPERL@

use lib qw(@PERLLIBDIR@);
use Globals;
use Validation;
use CGI qw/:standard/;          # use the CGI package
use SOAP::Lite;
use MIME::Base64;
use OpalServices;
use OpalTypes;
require "Utils.pm";

# get the directories using the new installation scheme
$meme_dir = "@MEME_DIR@";	# installed directory
$logs = "$meme_dir/LOGS";
$bin = "$meme_dir/bin";
$PROGRAM = "MAST";
$service_url = "@OPAL@/MAST_@S_VERSION@";	
$email_contact = "meme\@nbcr.net";

# temporary files
$motif_file = "mast.motifs.$$";

# defaults
$MAX_UPLOAD_SIZE = 1000000;

# no errors yet
$nerrors = 0;

# get the parameters for the query
get_params();

# if there is no action specified, print an input form
if (! $action) {
  print_form() unless $nerrors;
} else {
  check_params();
  run_query();
}

##############################
# subroutines		     #
##############################

#
# print the input form
#
# Note: if query was included when this was called, that part of form
# is omitted.
#
sub print_form
{
  print <<EOF
Content-Type: text/html

<html>
<head>
<TITLE>$PROGRAM - Submission form</TITLE>
<!--- provide relative path to html directory (parent of cgi-bin) --->
<script language="javascript" type="text/javascript">var html_path = "../"</script>
<script src="../template-css.js" type="text/javascript"></script>
<script language="javascript" type="text/javascript">
<!--

function check(form) {
        var email = form.address.value;
        var email_verify = form.address_verify.value;

        if(!email) {
                alert("Please fill in the 'e-mail address' field.");
                return false;
        }
        if(!email_verify) {
                alert("Please fill in the 'Re-enter email address' field.");
                return false;
        }
        if(!email.match(email_verify)) {
                alert("Email addresses do not match.");
                return false;
        }
        if(!email_verify.match(email)) {
                alert("Email addresses do not match.");
                return false;
        }
}


-->
</script>
</HEAD>
<script src="../template-css.js" type="text/javascript"></script>
<body class="body">
      <script src="../template-header.js" type="text/javascript"></script>
      <FORM ENCTYPE = "multipart/form-data" METHOD = "POST" ACTION ="mast-opal.cgi">
      <TABLE>
        <COL WIDTH="20%">
        <THEAD VALIGN="CENTER">
          <TR>
            <TD width="350"><img src="../images/mast.png" alt="$PROGRAM logo"><br>
              <center>
                Version @S_VERSION@ 
              </center>
            <TD align="left" valign="bottom"><p align="justify">Use this form to submit motifs to <B>$PROGRAM</B> to be used in searching a sequence database. </p>
          </TR>
      </TABLE>
      <fieldset>
      <legend>Data Submission Form</legend>
      <nobr>
      <center>
        <label class="mainheadingmedium">Required</label>
      </center>
      <table align="center">
        <tr>
          <td valign="top">
            Your <A HREF="../mast-input.html#e-mail"><B>e-mail address:</B></A>
            <br>            
	    <INPUT class="maininput" TYPE = "TEXT" SIZE = 30 NAME = "address" value="$address">
            <br>
            Re-enter <b>e-mail address:</b> <br>
            <INPUT class="maininput" TYPE = "TEXT" SIZE = 30 NAME = "address_verify" value="$address_verify">
            <br>
EOF
    ;

  # print the input fields for the motif file unless already input
  if (! $inline_motifs) {
    print <<EOF
            <p>
	      Your <A HREF="../mast-input.html#motif-file"><B>motif</B></A> file:
	      <INPUT class="maininput" NAME="motifs" TYPE="file">
	      <BR>
              <A HREF="../examples/sample-motif.dna">Sample DNA motif</A>, right click and "save target as" to download.
            </p>
          </td>
EOF
     ;
  } else {
    print <<EOF
	    <p>
	      <h3>$PROGRAM will search using your previously provided motifs. (MEME motifs from sequences in file <tt>'$inline_name'</tt>)</h3>
	      <input type="hidden" name="inline_motifs" value="$inline_motifs">
	      <input type="hidden" name="inline_name" value="MEME_motifs_from_sequences_in_file_$inline_name">
	    </p>
          </td>
EOF
      ;
  }

  # print the list of databases
  print <<EOF
          <td valign="top"><A HREF="../mast-input.html#databases">Sequence database</A> to search--select <B>one</B> of the following:
	    <p>
	      A <A HREF="../mast-databases.html"><B>$PROGRAM database</B></A>:
	      <SELECT NAME = "database">
		<OPTION SELECTED VALUE = '"" "" "" "" ""'>
EOF
    ;

  while (<DB_NAMES>) {
    next if (/^#/ || /^\s*$/);		# skip comments, blank lines
    chop;
    @fields = split("\t");
    print "\t\t  <OPTION VALUE='$fields[0]\t$fields[1]\t$fields[2]\t$fields[3]\t$fields[4]'> $fields[4]\n";
  }
  close(DB_NAMES);

  # finish form
  print <<EOF
              </SELECT>
            </p>
            <p>
              <b>or</b>
	    </p>
	    <p>
	      Your <A HREF="../mast-input.html#FASTA"><B>FASTA</B></A> sequence file ($MAX_UPLOAD_SIZE sequence characters maximum):<BR>
	      <INPUT class="maininput" NAME="upload_db" TYPE="file">
	      <br>
	      <A HREF="../examples/sample-kabat.seq">Sample</A> DNA database. Right click and "save target as" to download. 
	    </p>
          </td>
        </tr>
      </table>
      <p></p>
      <center>
        <label class="mainheadingmedium">Optional</label>
      </center>
      <table>
        <tr>
          <td valign="top">
            <A HREF="../mast-input.html#description"><B>Description</B></A> of your motifs:
            <INPUT class="maininput" TYPE = "TEXT" SIZE = 40 NAME = "subject">
            <p>
            <A HREF="../mast-input.html#ev"><B>Display sequences with <I>E</I>-value below:</B></A>
            <SELECT NAME = "ev">
              <OPTION VALUE = "-ev 0.01"> 0.01
              <OPTION VALUE = "-ev 0.1"> 0.1
              <OPTION VALUE = "-ev 1"> 1
              <OPTION SELECTED VALUE = "-ev 10"> 10
              <OPTION VALUE = "-ev 20"> 20
              <OPTION VALUE = "-ev 50"> 50
              <OPTION VALUE = "-ev 100"> 100
              <OPTION VALUE = "-ev 200"> 200
              <OPTION VALUE = "-ev 500"> 500
              <OPTION VALUE = "-ev 1000"> 1000
            </SELECT>
	    </p>
	    <p>
            <A HREF="../mast-input.html#mev"><B>Ignore motifs if <I>E</I>-value above:</B></A>
            <SELECT NAME = "mev">
              <OPTION SELECTED VALUE = ""> use all motifs
              <OPTION VALUE = "-mev 100"> 100
              <OPTION VALUE = "-mev 50"> 50
              <OPTION VALUE = "-mev 20"> 20
              <OPTION VALUE = "-mev 10"> 10
              <OPTION VALUE = "-mev 5"> 5
              <OPTION VALUE = "-mev 2"> 2
              <OPTION VALUE = "-mev 1"> 1
              <OPTION VALUE = "-mev .5"> .5
              <OPTION VALUE = "-mev .2"> .2
              <OPTION VALUE = "-mev .1"> .1
              <OPTION VALUE = "-mev .05"> .05
              <OPTION VALUE = "-mev .02"> .02
              <OPTION VALUE = "-mev .01"> .01
              <OPTION VALUE = "-mev .005"> .005
              <OPTION VALUE = "-mev .002"> .002
              <OPTION VALUE = "-mev .001"> .001
              <OPTION VALUE = "-mev 1e-5"> 1e-5
              <OPTION VALUE = "-mev 1e-10"> 1e-10
              <OPTION VALUE = "-mev 1e-50"> 1e-50
              <OPTION VALUE = "-mev 1e-100"> 1e-100
            </SELECT>
            </p>
	    <p>
            <INPUT class="mainbutton" TYPE = "CHECKBOX" NAME = "use_seq_comp" value="-comp">
            <A HREF="../mast-input.html#use_seq_comp"><B> Use individual sequence composition</B></A> <BR>
            in <I>E</I>- and <I>p</I>-value calculation </td>
          <td valign="top"><INPUT class="mainbutton" TYPE = "CHECKBOX" NAME = "use_seq_p" value="-seqp -mt 0.01">
            <A HREF="../mast-input.html#use_seq_p"><B>Scale motif display threshold</B> </A> by sequence length 
	    <p>
            <center>
              <B>DNA-ONLY OPTIONS</B>
            </center>
	    </p>
	    <p>
            <INPUT class="mainbutton" TYPE = "CHECKBOX" NAME = "dna" value="-dna">
            <A HREF="../mast-input.html#dna"><B>Search nucleotide</B></A> database with protein motifs
            </p>
            <p>
            Treatment of <A HREF="../mast-input.html#strands"><B>reverse complement</B></A> strands:              <SELECT NAME = "strands">
                <OPTION SELECTED VALUE = ",combine"> combine with given strand
                <OPTION VALUE = "-sep,separate"> treat as separate sequence
                <OPTION VALUE = "-norc,none"> none
              </SELECT>
            </p>
          </td>
        </tr>
      </table>
      <br>
      <center>
        <INPUT TYPE = "SUBMIT" name='action' value="Start search" onClick="return check(this.form)">
&nbsp &nbsp &nbsp
        <INPUT TYPE = "RESET" value="Clear Input">
        <br>
        <P>Please send comments and questions to: <A HREF="mailto:meme\@nbcr.net">meme\@nbcr.net</A></B>
      </center>
      </fieldset>
</FORM>

  <script src="../template-footer.js" type="text/javascript"></script>
</BODY>
</HTML>
EOF
    ;

} #print_form

#
# Make verification message in HTML
#
sub make_verification
{
  my ($query_url) = @_;

  if ($target_alphabet eq "DNA" && $strands_text) { 	# strands
    $strands_text = 
      "<LI> Treatment of reverse complement strands: <B>$strands_text</B>";
  } else {
    $strands_text = "";
  }
  if ($tranlate_dna) {				# translate dna
    $translate_dna_text = 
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
      "<LI> Using only motifs with <B><I>E</I>-value < $mev_text</B>";
  }
  if ($ev) {					# E-value threshold
    ($dummy, $ev_text) = split(/ +/, $ev);
    $ev_text = 
      "<LI>Displaying sequences with <B><I>E</I>-value < $ev_text</B>";
  }
  if ($use_seq_comp) {
    $comp_text = 
      "<LI>Adjusting p-values and E-values for <B>sequence composition</B>";
  }

  my $message = "Your job id is: <B> $jobid </B> <BR>
    You can view your job results at: <A HREF=\"$query_url\">$query_url</A> <BR>
    <HR>
    <UL>
    <LI> Description: <B>$subject</B>
    <LI> Motif file name: <B>$motif_file_name</B>
    <LI> Number of motifs: <B>$nmotifs</B>
    <LI> Total motif columns: <B>$total_cols</B>
    <LI> Motif alphabet: <B>$motif_alphabet</B>
    <LI> Database to search: <B>$db_menu_name ($db)</B>
    $db_descr
    $strands_text
    $translate_dna_text
    $ev_text
    $comp_text
    <LI> Motif display threshold: <B>$pvalue_text <I>p</I>-value < 0.0001 </B>
    $mev_text
    </UL>
  ";

  return($message);
} # make_verification

#
# Submit job to OPAL
#
sub submit
{
  $mast = OpalServices->new(service_url => $service_url);

  #
  # create the command
  #
  my $args = "motifs $db -df '$db_root' $options";
  #my $args = "motifs $db -df '$db_menu_name' $options";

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
  my $motifs = do {local $/; <INFILE>}; # perl idiom to slurp an entire file into a scalar
  close INFILE;
  $inputfile = InputFileType->new("motifs", $motifs);
  push(@infilelist, $inputfile);
  # 2) Uploaded sequence file
  if ($db_alphabet ne "local") {
    $inputfile = InputFileType->new($db, $uploaded_data);
    push(@infilelist, $inputfile);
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
    $query_url =~ s/$rel_url/querystatus.cgi?jobid=$jobid&service=$PROGRAM/;

    #print redirect(-uri=>$query_url,-status=>302);
    my $verify = make_verification($query_url);
    send_verification($address, $email_contact, $jobid, $verify);
    if ($nerrors == 0) {
      print_headers($PROGRAM);
      print $verify;
      print "You will also receive a confirming message at your email address: <B>$address</B>.";
    }
  } else {
    $code = $result->faultcode;
    $errmsg = $result->faultstring;
    &whine("Your job submission resulted in a fault.<br>  Code: $code<br>  Message: $errmsg<br>");   }
} # submit

#
# get parameters from the input
#
sub get_params
{
  # command options
  $options = " -remcorr";

  # retrieve the fields from the form
  $action = param('action');
  $address = param('address');
  $address_verify = param('address_verify');
  $subject = param('subject');
  $inline_motifs = param('inline_motifs');
  $inline_name = param('inline_name'); $options .= " -mf '$inline_name'" if $inline_name;
  $subject =~ s/[^\w:;-_"()<>%]/ /g;    # remove funny characters
  @database = split(/\t/, param('database'));
  $upload_db_name = param('upload_db');

  $translate_dna = param('dna'); $options .= " $translate_dna" if $translate_dna;
  $use_seq_p = param('use_seq_p'); $options .= " $use_seq_p" if $use_seq_p;
  $ev = param('ev'); $options .= " $ev" if $ev;
  $use_seq_comp = param('use_seq_comp'); $options .= " $use_seq_comp" if $use_seq_comp;
  ($strands, $strands_text) = split(/,/, param('strands')); $options .= " $strands" if $strands;
  $mev = param('mev'); $options .= " $mev" if $mev;

  # name and file handle of motif file
  $motif_file_name = $inline_motifs ? $inline_name : param('motifs'); 
  $options .= " -mf '$motif_file_name'" if $motif_file_name;

  # get the list of databases; done here so that whine works
  open(DB_NAMES, "<$meme_dir/etc/mast_db_names") || whine("Cannot open list of databases.");
} # get_params

#
# check the user input
#
sub check_params
{
  # set working directory to LOGS directory
  chdir($logs) || &whine("Can't cd to $logs");

  # check that valid email address was provided
  check_address($address);

  # create file containing motifs
  $motifs_found = 
    upload_motif_file($motif_file_name, $motif_file, $inline_motifs);

  # check motifs and get the alphabet
  ($motifs_found, $motif_alphabet, $nmotifs, $total_cols) = 
    check_meme_motifs($motif_file) if ($motifs_found);

  # Choose the appropriate database
  if ($motif_alphabet) {
    ($db, $db_alphabet, $target_alphabet, $db_root, $prot_db, $nuc_db, $short_seqs, $db_menu_name, $db_long_name, $db_descr) =
      get_db_name($motif_alphabet, $upload_db_name, $translate_dna, @database);
  }

} # check_params

#
# Submit the query
#
sub run_query
{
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
} # run_query

