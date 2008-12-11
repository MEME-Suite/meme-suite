#!@WHICHPERL@
##
## tomtom.cgi made from tomtom.pl by make
##
## $Id:$
##
## $Log$
##

# Combination CGI to:
# 1) Create the tomtom input form
# 2) Parse input form and execute query on local host

use lib qw(@PERLLIBDIR@);
use Validation;
require "ParseParam.pm";
require "Utils.pm";

$dir = "@MEME_DIR@";		# installed directory
$bin_dir = "$dir/bin";		# directory for executables
$out_dir = "../output";         # directory for results
$db_dir = "$dir/db/motif_databases";       # directory containing dbs
$jaspar_db = "jaspar_sites_core.meme";
$transfac_db = "transfac_matrix.meme";
$scpd_db = "scpd_matrix.meme";
$macisaac_db = "macisaac_yeast.v1.meme";
$flyreg_db = "flyreg.v2.meme";
$dpinteract_db = "dpinteract.meme";
$regtransbase_db = "regtransbase.meme";
$prodoric_db = "prodoric.meme";
$REFRESH = 20;
$PROGRAM = "TOMTOM";
$email_contact = '@contact@';

parseParameters();

# if there is no action specified, print an input form
if (! $PARAMETERS{TARGET_ACTION}) {
  print_form();
} else {
  run_query();
  system("chmod 0777 $out_dir/$res_dir/*"); # make all files deletable
}

################################################################################
# Subroutines
################################################################################

#
# print the tomtom input form
# 
# Note: if query was included when this was called, that part of form
# is omitted.
#
sub print_form 
{
  my $action = "tomtom.cgi";
  my $logo = "../images/tomtom_logo.png";
  my $alt = "$PROGRAM logo";
  my $form_description = qq {  
<B>
Use this form to use <A HREF="../doc/tomtom.html"><CODE>TOMTOM</CODE></A>
to compare your DNA motif against a database of known motifs
(e.g., JASPAR or Transfac).
</B>
<BR>
<CODE>TOMTOM</CODE> will rank the motifs in the target
database by the <I>E</I>-value of the similarity score.
<CODE>TOMTOM</CODE> outputs the <I>E</I>-value of
each match, and an alignment of LOGOs representing your query
and the target motif it matches.  For JASPAR and Transfac
searches, you can click on the motif ID to get more information.
(A Transfac license is required for viewing Transfac details.)
  }; # end quote

  #
  # required section
  #

  # See if the query has been input already
  # Put it in a hidden field if it has.
  my $req_left, $req_right;
  $query = $PARAMETERS{QUERY};
  if ($query) {
    $req_left = qq {
<H3>
TOMTOM will compare your uploaded motif 
with each motif in a DNA <B>motif database</B>.
</H3>
<INPUT TYPE="hidden" NAME="query" VALUE="
$query
">
    }; # end quote

  } else {

    $req_left = qq {
You can search a <B>single DNA motif</B> against
a DNA motif database.  The format for your motif should be as shown
on the right, with each column showing the counts of bases A, C, G and T
in that position of the motif.
<BR>
<BR>
<B>Paste your DNA motif here:</B>
<BR>
<TEXTAREA NAME="query" ROWS="4" COLS="50"></TEXTAREA>
    }; # end quote

    $req_right = qq {
<table border="1">
<B>
<caption>Example Motif</caption>
<tr>
<td>
<pre>
 3  3 19  0  1  0  2 26  5
 8  0  0  1  0  1 23  1 15
14  0  9 27 26  4  3  0  4
 3 25  0  0  1 23  0  1  4
</pre>
<input type="hidden" name="example_query" value="
 3  3 19  0  1  0  2 26  5
 8  0  0  1  0  1 23  1 15
14  0  9 27 26  4  3  0  4
 3 25  0  0  1 23  0  1  4
">
</B>
</td>
</tr>
</table>
<BR>
<input type="submit" name="target_action" value="Search with Example Motif">
    }; # end quote

  }

  $req_left .= qq {
<BR>
<BR>
<b>Select the DNA Motif Database to search:</b>
<br>
<!-- <Select> -->
<select name="TARGET_DB">
<option selected value="jaspar">JASPAR CORE
<option value="transfac">TRANSFAC (COMMERCIAL)
<option value="scpd">Yeast (SCPD)
<option value="macisaac">Yeast (MacIsaac v1) 
<option value="flyreg">Drosophila (FLYREG; Bergman & Pollard v2)
<!-- Need a conversion program for XMS to MEME 
<option value="bergman_fly">Drosophila (Bergman; v1.1)
-->
<option value="dpinteract">E. coli (DPINTERACT)
<option value="regtransbase">Prokaryotes (RegTransBase v4)
<option value="prodoric">Prokaryotes (Prodoric Release 8.9)
</select>
<BR>
<BR>
<b>Select the Motif Column Comparison Function:</b>
<BR>
<!-- <Select> -->
<select name="DIST">
<option selected value="pearson">Pearson correlation coefficient (pearson)
<option value="ed">Euclidean distance (ed)
<option value="sandelin">Sandelin-Wasserman similarity function (sandelin)
<!-- 
<option value="allr">Average log-likelihood ratio (allr)
<option value="chi">Pearson chi square test (chi)
<option value="fish">Fisher-Irwin exact test (fisher)
<option value="kullback">Kullback-Leibler divergence (kullback)
-->
</select>
  }; # end quote

  $req_right .= qq {
<BR>
<BR>
<TABLE>
<B>
<CAPTION>Example Alignment</CAPTION>
</B>
<TR>
<TD>
<IMG SRC="../images/logo_alignment.png" WIDTH="200" BORDER="1">
</TD>
</TR>
</TABLE>
  }; # end quote

  my $required = make_input_table("Required", $req_left, $req_right);

  # add the required fields that are not used here but checked for
  # by the javascript
  $required .= qq {
<INPUT TYPE="hidden" name="address" value="none">
<INPUT TYPE="hidden" name="address_verify" value="none">
  }; # end quote


  #
  # optional arguments
  #

  my $descr = "motif";
  my $descr_doc = "../mast-input.html#description";
  my $opt_left = make_description_field($descr, $descr_doc, $description);

  my $opt_right = "";

  my $optional = make_input_table("Optional", $opt_left, $opt_right);

  #
  # print final form
  #
  my $form = make_submission_form(
    make_submission_form_header($PROGRAM),
    make_submission_form_top($action, $logo, $alt, $form_description),
    $required,
    $optional,
    make_submit_button("Start search", $email_contact),
    make_submission_form_bottom(),
    make_submission_form_tailer()
  );
  print "Content-Type: text/html\n\n$form";

} # print_form

#
# run a tomtom query nice-d
#
sub run_query {

  #umask 0777;

  # create a temporary directory name
  srand( time() ^ ($$ + ($$ << 15)) );
  my $random1 = int(rand(1) * 100000000);
  my $random2 = int(rand(1) * 100000000);
  $res_dir = "tomtom_${random1}_${random2}";
  mkdir "$out_dir/$res_dir";
  chmod 0777, "$out_dir/$res_dir";

  $final_out = "$out_dir/$res_dir/tomtom_web.html";

  open OUT, ">$final_out";
  print OUT <<EOF
<HTML>
<HEAD><TITLE>$PROGRAM Job Status Report</TITLE>
<META HTTP-EQUIV="expires" CONTENT="Sun 1 Jan 1997 00:00:00 GMT">
<META HTTP-EQUIV="Refresh" CONTENT="$REFRESH">
</HEAD>
<h2>This page will be updated every $REFRESH seconds
and will be replaced with your results automatically.
<p>
Your search may take a few moments.
</p>
You may bookmark this page and return to it later.
</h2>
</BODY></HTML>
EOF
    ;
  close OUT;

  # create jaspar formatted query
  $jaspar = "$out_dir/$res_dir/query.pfm";
  open (OUT, ">$out_dir/$res_dir/query.pfm");
  $action = $PARAMETERS{TARGET_ACTION};
  if ($action eq "Search with Example Motif") {
    $query = $PARAMETERS{EXAMPLE_QUERY};
  } else {
    $query = $PARAMETERS{QUERY};
  }

  # check query
  unless ($query =~ /\S/) {
    whine("You must enter a motif.");
    return(1);
  }

  # create paramteter string
  $string = join(" ", %PARAMETERS);
  print OUT $query;
  close OUT;
  chmod 0777, "$jaspar";

  # Make meme formatted query
  $meme = "$out_dir/$res_dir/query.meme";
  $err = "$out_dir/$res_dir/jaspar2meme.err";
  $description = $PARAMETERS{DESCRIPTION};	# user input description
  $description =~ s/\s+/_/g;			# needed due to MEME BL format restrictions
  $status = system("$bin_dir/jaspar2meme -pseudo 1e-6 -pfm -descr \'$description\' $out_dir/$res_dir 1> $meme 2> $err");
  chmod 0777, "$meme";
  $error = `cat $err`; unlink "$err";
  if ($status) {
    &whine("An error occurred converting your motif to the proper format.<BR>
      JASPAR2MEME returned: $error"
    );
    return(1);
  }

  # set up the target db parameters
  $target_db_type = $PARAMETERS{TARGET_DB};
  if ($target_db_type eq "jaspar") {
    $target_db = "-target $db_dir/$jaspar_db -target-url-type jaspar";
  } elsif ($target_db_type eq "transfac") {
    $target_db = "-target $db_dir/$transfac_db -target-url-type transfac";
  } elsif ($target_db_type eq "scpd") {
    $target_db = "-target $db_dir/$scpd_db -target-url-type scpd";
  } elsif ($target_db_type eq "macisaac") {
    $target_db = "-target $db_dir/$macisaac_db -target-url-type macisaac";
  } elsif ($target_db_type eq "flyreg") {
    $target_db = "-target $db_dir/$flyreg_db -target-url-type flyreg";
  } elsif ($target_db_type eq "dpinteract") {
    $target_db = "-target $db_dir/$dpinteract_db -target-url-type dpinteract";
  } elsif ($target_db_type eq "regtransbase") {
    $target_db = "-target $db_dir/$regtransbase_db -target-url-type regtransbase";
  } elsif ($target_db_type eq "prodoric") {
    $target_db = "-target $db_dir/$prodoric_db -target-url-type prodoric";
  }

  # set up distance measurement type
  $dist = $PARAMETERS{DIST};

  # print the redirection
  print <<EOF
Content-Type: text/html

<html>
<head>
<title>
TOMTOM - Job Status Report
</title>
<meta name="author" content="Timothy Bailey">
</head>
<body>
EOF
    ;

  print "<center><h2>TOMTOM Job Status Report</h2></center>\n";
  print "<h2> Your results will be <a href='$final_out'> here</a>.<h2>\n";
  print "<p><h2>Running...</h2></p>\n";

  # run tomtom
  $err = "$out_dir/$res_dir/tomtom.err";
  $results = "$out_dir/$res_dir/tomtom.html";
  $status = system("nice -n +19 $bin_dir/tomtom -oc $out_dir/$res_dir -query $meme $target_db -dist $dist 2> $err");
  print "<h2>Done.</h2>\n";
  $error = `cat $err`; unlink "$err";
  if ($status) {
    print "<BR>An error occurred running TOMTOM.<BR>
      TOMTOM returned: $error"
  } else {
    $status = system("mv -f $results $final_out >& $err");
    $error = `cat $err`; unlink "$err";
    if ($status) {
      print "<BR>An error occurred in mv.<BR>
	mv returned: $error"
    }
  }
  print " </body> </html>\n";

} # run_query
