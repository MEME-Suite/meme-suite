#!@WHICHPERL@
##
## $Id$
##
## $Log$
## Revision 1.1  2005/07/25 23:25:23  nadya
## Initial revision
##
##

 
use lib qw(@PERLLIBDIR@);
use Globals;

$host = $ARGV[0];

if (((gethostbyname($host))[4])) { 	# Check using gethostbyname
  exit 0;				# good
} else {				# Check using nslookup
  $result = `nslookup -q=mx $host 2>&1`;
  if ($result =~ /\*\*\*/ ) {
    exit 1;				# bad
  } else {
    exit 0;				# good
  }
}
