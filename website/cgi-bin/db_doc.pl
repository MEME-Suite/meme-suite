#!@WHICHPERL@
##
## $Id: $
## $Log:$
## $Rev:$ $Date:$ $Author:$ 

use lib qw(@PERLLIBDIR@);
require "Utils.pm";

# get the directories using the new installation scheme
$dir = "@MEME_DIR@";	# installed directory

print_form();

# defaults
sub print_form {

  my $form;

  $form .= make_html_doc_header();

  $form .= "<h1 align='center'>Sequence Databases</h1>\n";

  $form .= get_database_doc();

  $form .= make_html_doc_tailer();

  #
  # print final form
  #
  print "Content-Type: text/html\n\n$form";

} # print_form

sub get_database_doc {
  my $content;

  my $first = 1;
  open(DB_NAMES, "<$dir/etc/mast_db_names.csv") || whine("Cannot open list of databases.");
  while (<DB_NAMES>) {
    next if (/^#/ || /^\s*$/);          # skip comments, blank lines
    chop;
    @fields = split(",");
    # remove invisible whitespace from name and yes/no fields
    my $i;
    for ($i=0; $i<4; $i++) {
      $fields[$i] =~ s/\s+//g;
    }
    if ($fields[0] eq "") {
      # header
      $content .= "</dl>\n" unless $first;
      $first = 0;
      $content .= "<hr><h3>$fields[4]</h3><hr>\n<dl>";
    } else {
      $content .= "<dt><b>$fields[4]</b></dt>\n";
      $content .= "<dd>$fields[5]</dd>\n";
      #$content .= "<dd>source: $fields[6]</dd>\n";
    }
  }
  close(DB_NAMES);
  return($content);
} # get_database_doc
