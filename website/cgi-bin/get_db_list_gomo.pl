#!/usr/bin/perl -w

# This script copies the list of supported databases to
# the client. It is intended to support clients using 
# XMLHttpRequest to update a selection list of supported databases
# on a web page.

use CGI;
use CGI::Carp qw(fatalsToBrowser set_message);

# Set standard message for error reporting.
set_message('Please report this message to <a href="mailto:@contact@">@contact@</mailto>.');

my $dir = "@MEME_DIR@";	# Installation directory
my $cgi = new CGI;
# Open list of supported databases.
my $result = open(DB_NAMES, "<$dir/etc/gomo_db.csv"); 

if (not $result) {
  print $cgi->header(-status=>'500 Internal Server Error');
  die "Unable to open the list of supported databases.\n";
}
else {
  print "Content-type: text/plain\n\n";

  while (<DB_NAMES>) {
  	#check if file realy exists
  	if (-e "@MEMEDB@/gomo_databases/".$_.".na")
    	print $_;
  }
  close(DB_NAMES);
}


