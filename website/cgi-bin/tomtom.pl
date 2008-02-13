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
use Globals;
use Validation;
require "ParseParam.pm";

$BIN_DIR = "$MEME_BIN";         # directory for executables
$OUT_DIR = "../output";         # directory for results
$DB_DIR = "$MEME_DIR/db/motif_databases";       # directory containing dbs
$jaspar_db = "jaspar_sites_core.meme";
$transfac_db = "transfac_matrix.meme";
$scpd_db = "scpd_matrix.meme";
$REFRESH = 20;
$SERVICE = "TOMTOM";

parseParameters();

# if there is no action specified, print an input form
if (! $PARAMETERS{ACTION}) {
  print_form();
} else {
  run_query();
  system("chmod 0777 $OUT_DIR/$RES_DIR/*"); # make all files deletable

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
  print <<EOF
Content-Type: text/html 

<html>
<head>
  <title>TOMTOM - Submission Form (Beta version)</title>
  <!--- provide relative path to html directory (parent of cgi-bin) --->
  <script language="javascript" type="text/javascript">var html_path = "../"</script>
  <script src="../template-css.js" type="text/javascript"></script>
  <meta name="author" content="Shobhit Gupta & Timothy Bailey">
  <meta http-equiv="Content-Language" content="en-us">
</head>

<style type="text/css">
  hr { color: 02656A; background-color: 02656A; height: 2px; border: 0;}
</style>

<body class="body">
  <script src="../template-header.js" type="text/javascript"></script>

  <form enctype="multipart/form-data" method="post" action="tomtom.cgi">

    <table border="0">
      <tr>
	<td colspan="2" align="center">
	  <span style="font-size: 30pt; color: #02656A;">TOMTOM</font></span>
	  <br>
	  <span style="font-size: 12pt">Motif Comparison Tool</span>
	  <hr>
	  Version 4.0.0 (Beta)
	</td>
	<td valign="bottom" rowspan="2">
	  <p align="justify">
	    <b>
	      Use this form to use <a href="../doc/tomtom.html"><code>TOMTOM</code></a>
	      to compare your DNA motif against a database of known motifs 
	      (e.g., JASPAR or Transfac).
	    </b>
	    <br>
	    <code>TOMTOM</code> will rank the motifs in the target
	    database by the <i>E</i>-value of the similarity score.
	    <code>TOMTOM</code> outputs the <i>E</i>-value of
	    each match, and an alignment of LOGOs representing your query
	    and the target motif it matches.  For JASPAR and Transfac
	    searches, you can click on the motif ID to get more information.
	    (A Transfac license is required for viewing Transfac details.)
	  </p>
	</td>
      </tr>
      <tr>
	<td><img src="../images/logo_alignment.png" width="250" border="1"></td>
      </tr>
    </table>
    <p></p>

    <fieldset>
      <legend>Data Submission Form</legend>
	  <table border="0">
EOF
  ;

  # See if the query has been input already
  # Put it in a hidden field if it has.
  $query = $PARAMETERS{QUERY};
  if ($query) {
    print <<EOF
            <tr><h3>
	      TOMTOM will compare your uploaded motif 
	      with each motif in a DNA <b>motif database</b>.
              </h3>
              <input type="hidden" name="query" value="
$query
">
            </tr>
EOF
    ;
  } else {
    print <<EOF
	    <tr>
	      <td>
		You can search a <b>single DNA motif</b> against
		a DNA motif database.  The format for your motif should be as shown
		on the right, with each column showing the counts of bases A, C, G and T
		in that position of the motif.
	      </td>
	      <td>
		<table border="1">
		  <caption>Example Motif</caption>
		  <tr><td><b>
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
		</b></td></tr></table>
	      </td>
	    <tr>  
	      <td></td>
	      <td><input type="submit" name="action" value="Search with Example Motif"></td>
	    <tr>
	      <td colspan="2">
		<b>Paste your DNA motif here:</b><br>
		<textarea name="query" rows="4" cols="100"></textarea>
	      </td>
	    </tr>
EOF
   ;
  }

  # print rest of form
  print <<EOF
	  <tr>
	    <td>
	      <b>Select the DNA Motif Database to search:</b><br>
	      <!-- <Select> -->
	      <select name="TARGET_DB">
	      <option selected value="jaspar">JASPAR CORE
	      <option value="transfac">TRANSFAC (COMMERCIAL)
	      <option value="scpd">SCPD
	      </select>
	      <!-- </Select> -->
	    </td>
            <td>
	      <b>(Optional)</b> Enter a description of your motif here:
	      <input class="maininput" type="text" name="description" size="40"></input>
            </td>
	  </tr>
	  <tr>
	    <td>
	      <b>Select the Motif Column Comparison Function:</b><br>
	      <!-- <Select> -->
	      <select name="DIST">
	      <option selected value="pearson">Pearson correlation coefficient (pearson)
	      <option value="rms">Euclidean distance (rms)
	      <option value="sandelin">Sandelin-Wasserman similarity function (sandelin)
	      <!-- 
	      <option value="allr">Average log-likelihood ratio (allr)
	      <option value="chi">Pearson chi square test (chi)
	      <option value="fish">Fisher-Irwin exact test (fisher)
	      <option value="kullback">Kullback-Leibler divergence (kullback)
	      -->
	      </select>
	      <!-- </Select> -->
	    </td>
	  </tr>
	  <tr>
	    <td>
	      <table border="0" align="left">
		<tr>
		  <td><input type="submit" name="action" value="Search"></td>
		  <td><input type="reset" value="Clear entries"></td>
		</tr>
	      </table>
	    </td>
	  </tr>
	  <tr>
	  </tr>
	</table>

      </fieldset> 

      <p align="center">
	Please send comments and questions to: <A HREF="mailto:meme\@nbcr.net">meme\@nbcr.net</A>.
      </p>

    </form>

    <script src="../template-footer.js" type="text/javascript"></script> 
  </body>
</html>
EOF
  ;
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
  $RES_DIR = "tomtom_${random1}_${random2}";
  mkdir "$OUT_DIR/$RES_DIR";
  chmod 0777, "$OUT_DIR/$RES_DIR";

  $final_out = "$OUT_DIR/$RES_DIR/tomtom_web.html";

  open OUT, ">$final_out";
  print OUT <<EOF
<HTML>
<HEAD><TITLE>$SERVICE Job Status Report</TITLE>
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


  # print the redirection
  print <<EOF
Content-Type: text/html


<html>
<head>
<title>
TOMTOM - Job Status Report
</title>
<meta name="author" content="Timothy Bailey\">
</head>
<body>
EOF
    ;

  # create jaspar formatted query
  $jaspar = "$OUT_DIR/$RES_DIR/query.pfm";
  open (OUT, ">$OUT_DIR/$RES_DIR/query.pfm");
  $action = $PARAMETERS{ACTION};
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
  $meme = "$OUT_DIR/$RES_DIR/query.meme";
  $err = "$OUT_DIR/$RES_DIR/jaspar2meme.err";
  $description = $PARAMETERS{DESCRIPTION};	# user input description
  $description =~ s/\s+/_/g;			# needed due to MEME BL format restrictions
  $status = system("$BIN_DIR/jaspar2meme -pseudo 1e-6 -pfm -descr \'$description\' $OUT_DIR/$RES_DIR 1> $meme 2> $err");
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
    $target_db = "-target $DB_DIR/$jaspar_db -target-url-type jaspar";
  } elsif ($target_db_type eq "transfac") {
    $target_db = "-target $DB_DIR/$transfac_db -target-url-type transfac";
  } elsif ($target_db_type eq "scpd") {
    $target_db = "-target $DB_DIR/$scpd_db";
  }

  # set up distance measurement type
  $dist = $PARAMETERS{DIST};

  print "<center><h2>TOMTOM Job Status Report</h2></center>\n";
  print "<h2> Your results will be <a href='$final_out'> here</a>.<h2>\n";
  print "<p><h2>Running...</h2></p>\n";

  # run tomtom
  $err = "$OUT_DIR/$RES_DIR/tomtom.err";
  $results = "$OUT_DIR/$RES_DIR/tomtom.html";
  $status = system("nice -n +19 $BIN_DIR/tomtom -oc $OUT_DIR/$RES_DIR -query $meme $target_db -dist $dist 2> $err");
  print "<h2>Done.</h2>\n";
  $error = `cat $err`; unlink "$err";
  if ($status) {
    &whine("An error occurred running TOMTOM.<BR>
      TOMTOM returned: $error"
    );
    print " </body> </html>\n";
  } else {
    $status = system("mv -f $results $final_out >& $err");
    $error = `cat $err`; unlink "$err";
    if ($status) {
      &whine("An error occurred in mv.<BR>
	mv returned: $error"
      );
    }
  }
  print " </body> </html>\n";

} # run_query

#
# print an error message, bump the error count and continue
#
sub whine
{
  if ($nerrors == 0) {
    print "
      <H1>Error Report:</H1>
      <HR>
    ";
  }   
  print "<B><pre>@_</pre></B>\n";
  $nerrors++;
} # whine
