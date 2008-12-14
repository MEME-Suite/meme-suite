#!@WHICHPERL@ -w

#
# Output the documentation on supported databases.
# 

#use strict;
#use warnings;
use lib qw(@PERLLIBDIR@);
require "Utils.pm";                     # must come before "whines"
use CGI qw/:standard/;
use CGI::Carp qw(fatalsToBrowser set_message);

my $dir = "@MEME_DIR@";    # installed directory

my $cgi = new CGI;

$dbnames = "$dir/etc/" . param('db_names');

# Open list of supported databases.
my $result = open(DB_NAMES, "<$dbnames");

if (not $result) {
  print $cgi->header(-status=>'500 Internal Server Error');
  die "Unable to open the list of supported databases.\n";
}
else {
  # read in the file
  my @lines = <DB_NAMES>; 
  close(DB_NAMES);
 
  # get the number of separator lines
  my @categories = ();
  for $_ (@lines) {
    next if (/^#/ || !/\S/);		# skip comments and blank lines
    my @fields = split(/,/);
    if ($fields[0] !~ /\S/ && $fields[4] =~ /\S/) {
      $fields[4] =~ s/^-+//g; $fields[4] =~ s/-+$//g;
      push(@categories, $fields[4]) 
    }
  } 

  my $form = "<html>\n";
  $form .= make_form_header("Sequence Databases", "Documentation");
  $form .= start_body(@categories);
  $form .= add_dbs(@lines);
  $form .= finish_body();
  $form .= "</html>";

  print "Content-type: text/html\n\n$form";
}

sub start_body {
  my (@categories) = @_;

  # create list of categories
  my ($cat, $i, $cat_descr);
  $i = 1;
  foreach $cat (@categories) {
    $cat_descr .= "<li><h3><a href=#cat$i>$cat</a></h3>\n";
    $i++;
  }
  my $ncats = @categories;

  my $content = qq %
   <body class="body">
    <table class="maintable">
      <tr>
        <td class="maintablewidth">
          <div id="main">
            <script src="../doc/meme-suite-logo.js" type="text/javascript"></script>
            <noscript>
              <h1>MEME Suite</h1>
              The MEME Suite web application requires the use of JavaScript
              <br />
              Javascript doesn't seem to be available on your browser.
            </noscript>
            <hr />
            <h1 align="center">Sequence databases available for search</h1>

            <hr />
            <h3>The sequence databases that can be searched are grouped into
            $ncats categories:</h3>
            <ul> 
              $cat_descr
            </ul>
  %; 	# end of quote
} # start_body

sub add_dbs {
  my (@lines) = @_;

  my $i = 1;
  my $content;

  foreach $_ (@lines) {
    next if (/^#/ || !/\S/);		# skip comments and blank lines
    my @fields = split(/,/);
    if ($fields[0] !~ /\S/) {
      $fields[4] =~ s/^-+//g; $fields[4] =~ s/-+$//g;
      $content .= qq %
	    <a name="cat$i"></a>
	    <hr />
	    <h3>$fields[4]</h3>
	    <hr />
      % ; 		# end of quote
      $i++;
    } else {
      $content .= qq %
	    <dl>
	      <dt><b>$fields[4]</b></dt>
	      <dd>$fields[5]</dd>
	      <dd>(protein: $fields[1] nucleotide: $fields[2] short: $fields[3])</dd>
            </dl>
        % ; 		# end of quote
    }
  }
  $content .= qq %
	    <hr />
    % ;		# end of quote


  return($content);
} # add_dbs

sub finish_body {
  my $content .= qq %
            <script src="../template-footer.js" type="text/javascript"></script>
          </div>
        </td>

      </tr>
    </table>
   </body>
    % ; # end of quote

  return($content);
} # finish_body
