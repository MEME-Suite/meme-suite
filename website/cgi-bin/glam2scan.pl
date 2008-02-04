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
$meme_dir = "@MEME_DIR@";	# installed directory
$logs = "$meme_dir/LOGS";
$bin = "$meme_dir/bin";
$service_url = "@OPAL@/GLAM2SCAN_@S_VERSION@";	
#$service_url = "@OPAL@/GLAM2_@S_VERSION@";	
$email_contact = "meme\@nbcr.net";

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

#exit(0);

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
<TITLE>GLAM2SCAN - Submission form</TITLE>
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
      <FORM ENCTYPE = "multipart/form-data" METHOD = "POST" ACTION ="glam2scan.cgi">
      <TABLE>
        <COL WIDTH="20%">
        <THEAD VALIGN="CENTER">
          <TR>
            <TD width="350"><img src="../images/glam2scan_logo.png" alt="GLAM2SCAN logo"><br>
              <center>
                Version @S_VERSION@ 
              </center>
            <TD align="left" valign="bottom"><p align="justify">Use this form to submit a GLAM2 alignment to <B>GLAM2SCAN</B> to be used in searching a sequence database. </p>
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
	      <h3>GLAM2SCAN will search using your uploaded alignment (<tt>$inline_name</tt>).</h3>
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
		<OPTION SELECTED VALUE = "none none none">
EOF
    ;

  while (<DB_NAMES>) {
    chop;
    @fields = split("\t");
    print "\t\t  <OPTION VALUE = \"$fields[0] $fields[1] $fields[2]\"> $fields[3]\n";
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

} #print_form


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
  <TITLE> GLAM2SCAN - Verification </TITLE>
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
        <A HREF=../help_alphabet.html>alphabets</A> which GLAM2SCAN recognizes.
      ");
    }
  }
} # get_alph

sub make_verification
{
  my ($query_url) = @_;

  if ($strands_text) { 			# strands
    $strands_text = $use_both ?
      "<LI> Searching forward and reverse strands" : "<LI> Searching forwards strand only";
  }

  my $message = "Your job id is: <B> $jobid </B> <BR>
    You can view your job results at: <A HREF=\"$query_url\">$query_url</A> <BR>
    You will also receive a confirming message at your email address:
    <B>$address</B>. <BR>
    <HR>
    <UL>
    <LI> Description: <B>$subject</B>
    <LI> Alignment file name: <B>$aln_file_name</B>
    <LI> Alphabet: <B>$alphabet</B>
    <LI> Database to search: <B>$database[0] ($db)</B>
    $db_descr
    $strands_text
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
  $content .= "Subject: GLAM2SCAN Submission Information (job $jobid)\n";
  $content .= "Content-type: text/html\n\n";
  $content .= $verify;

  open(SENDMAIL, "|$sendmail") or &whine("Can't open sendmail.<br>");
  print SENDMAIL $content;
  close SENDMAIL;
} # send_verification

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
  if ($db_type eq "uploaded") {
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
    $query_url =~ s/$rel_url/querystatus.cgi?jobid=$jobid&service=GLAM2SCAN/;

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
  #$subject =~ s/'/"/g;		# prevent problems with single quotes in subject
  $subject =~ s/[^\w:;-_"()<>%]/ /g;    # remove funny characters
  @database = split(/ +/, param('database'));
  $upload_db_name = param('upload_db');

  $both_str = param('-2'); $options .= " -2" if $both_str;

  # uploaded file
  $aln_file_name = param('aln'); 

  # get the list of databases
  open(DB_NAMES, "<$meme_dir/etc/mast_db_names") || whine("Cannot open list of databases");
} # get_params

#
# check the user input
#
sub check_params
{
  # set working directory to LOGS directory
  chdir($logs) || &whine("Can't cd to $logs");

  # check that valid email address was provided
  &check_address;

  #
  # create file containing alignment 
  #
  open(ALN, ">$aln_file") || &whine("Can't open file $aln_file: $!");
  if ($inline_aln) {				# process inline alignment
    $_ = $inline_aln;
    s/\r\n/\n/g;				# Windows -> UNIX eol
    s/\r/\n/g;					# MacOS -> UNIX eol
    print ALN $_;
    $aln_file_name = $inline_name;
  } else {					# process uploaded alignment
    while (<$aln_file_name>) {
      s/\r\n/\n/g;				# Windows -> UNIX eol
      s/\r/\n/g;				# MacOS -> UNIX eol
      print ALN $_;
    }
  }
  close (ALN);
  chmod 0777, $aln_file;

  #
  # check that alignment file was found and not empty
  #
  $_ = `wc $aln_file`;
  ($lines) = /\s+(\S+).*/;
  if ($lines == 0) {
    &whine("Your alignment file $aln_file_name was not found or was empty.  Please check its name and retry.");
  } else {
    $aln_found = 1;
  }

  # check that alphabet was provided
  if (!$alphabet) {
    whine("You must specify the alphabet of your alignment.  Please enter it on the form and retry.");
  }

  #
  # get the uploaded sequences if there are any
  #
  if ($upload_db_name eq "") {		# no uploaded sequences
    $db_type = "local";
    $db_descr = "";
    $seqs = "";
    if ($database[0] eq "none") {
      &whine("You must specify a supported database or upload a database.<BR>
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
    # get the database sequence alphabet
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

  # Check that the sequence alphabet is known and choose 
  # the appropriate database.
  # The actual name of the database file is in positions 1 (peptide)
  # or 2 (nucleotide) of $database.
  # If no such type exists, that name is "none".
  if ($alphabet) { 
    if ($alphabet eq "n") {
      $alph = "DNA";
      $db = $database[2];
    } elsif ($alphabet eq "p") {	# peptide alphabet
      $db = $database[1];
      $alph = "PROTEIN";
      $both_str = 0;			# disallow strands if DB is peptide
    } else {				# unknown alphabet
      &whine("Alignment alphabet is not found.");
    }
    # make sure right flavor of database exists
    if ($db eq "none") {
      if ($db_type eq "uploaded") {
	&whine("The uploaded database $database[0] seems to be $upload_alphabet but your alignment is $alph.");
      } elsif ($database[0] ne "none") {
	&whine("There is no $alph version of $database[0].");
      }
    }
  }
  if ($db_type eq "uploaded") { $db = "uploaded_db"; }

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
