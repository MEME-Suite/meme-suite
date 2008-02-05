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
require "Utils.pm";

# get the directories using the new installation scheme
$meme_dir = "@MEME_DIR@";	# installed directory
$logs = "$meme_dir/LOGS";
$bin = "$meme_dir/bin";
$service_url = "@OPAL@/GLAM2SCAN_@S_VERSION@";	
$email_contact = "glam2\@imb.uq.edu.au";
$PROGRAM = "GLAM2SCAN";

# temporary files
$aln_file = "glam2scan.aln.$$";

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
      <script src="../glam2-template-header.js" type="text/javascript"></script>
      <FORM ENCTYPE = "multipart/form-data" METHOD = "POST" ACTION ="glam2scan.cgi">
      <TABLE>
        <COL WIDTH="20%">
        <THEAD VALIGN="CENTER">
          <TR>
            <TD width="350"><img src="../images/glam2scan_logo.png" alt="$PROGRAM logo"><br>
              <center>
                Version @S_VERSION@ 
              </center>
            <TD align="left" valign="bottom"><p align="justify">Use this form to submit a GLAM2 alignment to <B>$PROGRAM</B> to be used in searching a sequence database. </p>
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
EOF
    ;

  # print the input fields for the alignment file unless already input
  if (! $inline_aln) {
    print <<EOF
            <p>
	      Your <A HREF=""><B>GLAM2 alignment</B></A> file:
	      <INPUT class="maininput" NAME="aln" TYPE="file">
	      <BR>
	      <A HREF="">Sample DNA alignment</A>, right click and "save target as" to download.
            </p>
EOF
     ;
  # print input for alphabet if not known
    if (! $alphabet) {
      print <<EOF
            <p>
              Specify the alphabet of your alignment:
              <br>
              <SELECT name="alphabet">
		<OPTION SELECTED VALUE="">
		<OPTION VALUE="n">nucleotide
		<OPTION VALUE="p">protein
              </SELECT>
            </p>
EOF
        ;
    }
    print("          </td>");
  } else {
    print <<EOF
	    <p>
	      <h3>$PROGRAM will search using your uploaded alignment (<tt>$inline_name</tt>).</h3>
	      <input type="hidden" name="alphabet" value="$alphabet">
	      <input type="hidden" name="inline_name" value="$inline_name">
	      <input type="hidden" name="inline_aln" value="$inline_aln">
	    </p>
          </td>
EOF
      ;
  }

  # print the list of databases
  print <<EOF
          <td valign="top"><A HREF="../mast-input.html#databases">Sequence database</A> to search--select <B>one</B> of the following:
            <p>
	      A <A HREF=""><B>database</B></A>:
	      <SELECT NAME = "database">
		<OPTION SELECTED VALUE = '"" "" "" "" ""'>
EOF
    ;

  while (<DB_NAMES>) {
    next if (/^#/ || /^\s*$/);          # skip comments, blank lines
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
	      <A HREF="../examples/sample-kabat.seq">Sample</A> DNA database.  Right click and "save target as" to download.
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
            <A HREF="../mast-input.html#description"><B>Description</B></A> of your alignment:
            <INPUT class="maininput" TYPE = "TEXT" SIZE = 40 NAME = "subject">
          </td>
          <td>
              <B>DNA-ONLY OPTIONS</B>
            </center>
	    </p>
	    <p>
            <INPUT class="mainbutton" TYPE="CHECKBOX" NAME="-2" checked="yes" value="1">
            <b>Examine both strands</b> - forward and reverse complement
            </p>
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
          <P align="center">Please send comments and questions to: <A HREF="mailto:&#x67;&#108;&#x61;&#x6d;&#50;&#x40;&#105;&#x6d;&#x62;&#x2e;&#117;&#x71;&#46;&#101;&#100;&#x75;&#46;&#97;&#117;">click here</A.
      </center>
      </fieldset>
</FORM>

  <script src="../template-footer.js" type="text/javascript"></script>
</BODY>
</HTML>
EOF
    ;

} # print_form

#
# Create an HTML verification message
#
sub make_verification
{
  my ($query_url) = @_;

  if ($strands_text) { 			# strands
    $strands_text = $use_both ?
      "<LI> Searching forward and reverse strands" : "<LI> Searching forwards strand only";
  }

  my $message = "Your job id is: <B> $jobid </B> <BR>
    You can view your job results at: <A HREF=\"$query_url\">$query_url</A> <BR>
    <HR>
    <UL>
    <LI> Description: <B>$subject</B>
    <LI> Alignment file name: <B>$aln_file_name</B>
    <LI> Alphabet: <B>$motif_alphabet</B>
    <LI> Database to search: <B>$db_menu_name ($db)</B>
    $db_descr
    $strands_text
    </UL>
  ";

  return($message);
} # make_verification

#
# Submit the job to OPAL
#
sub submit
{
  $service = OpalServices->new(service_url => $service_url);

  #
  # create the command
  #
  my $args = "$options $alphabet aln $db";

  #
  # start OPAL request
  #
  $req = JobInputType->new();
  $req->setArgs($args);

  #
  # create list of OPAL file objects
  #
  @infilelist = ();
  # 1) Alignment File
  open INFILE, $aln_file;
  my $aln = do {local $/; <INFILE>}; # perl idiom to slurp an entire file into a scalar
  close INFILE;
  $inputfile = InputFileType->new("aln", $aln);
  push(@infilelist, $inputfile);
  # 2) Uploaded sequence file
  if ($db_alphabet ne "local") {
    $inputfile = InputFileType->new($db, $seqs);
    push(@infilelist, $inputfile);
  }

  # Add file objects to request
  $req->setInputFile(@infilelist);
  # Submit the request to OPAL
  $result = $service->launchJob($req);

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
    &whine("Your job submission resulted in a fault.<br>  Code: $code<br>  Message: $errmsg<br>");   
  }

} # submit

#
# get parameters from the input
#
sub get_params
{
  # command options
  $options = "";

  # retrieve the fields from the form
  $action = param('action');
  $address = param('address');
  $address_verify = param('address_verify');
  $subject = param('subject');
  $alphabet = param('alphabet'); #$alphabet = "n" unless $alphabet;
  $inline_aln = param('inline_aln');
  $inline_name = param('inline_name'); # $options .= " -mf '$inline_name'" if $inline_name;
  $subject =~ s/[^\w:;-_"()<>%]/ /g;    # remove funny characters
  @database = split(/\t/, param('database'));
  $upload_db_name = param('upload_db');

  $both_str = param('-2'); $options .= " -2" if $both_str;

  # uploaded file
  $aln_file_name = $inline_aln ? $inline_name : param('aln'); 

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

  # create file containing alignment 
  $aln_found = 
    upload_motif_file($aln_file_name, $aln_file, $inline_aln);

  # check that alphabet was provided
  if (!$alphabet) {
    whine("You must specify the alphabet of your alignment.  Please enter it on the form and retry.");
  }

  # Choose the appropriate database
  if ($alphabet) {
    $motif_alphabet = $alphabet eq "p" ? "PROTEIN" : "DNA"; 
    my $tranlate_dna = 0;		# GLAM2SCAN can't scan DNA with protein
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
  if ($aln_file) {unlink $aln_file}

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
