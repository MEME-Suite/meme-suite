#!@WHICHPERL@
##
## $Id$
##
## $Log$
## $Rev$ $Date$ $Author$
## uses opal to query job status
##

use lib qw(@PERLLIBDIR@);
use Globals;
use Validation;
use CGI qw/:standard/;          # use the CGI package
use SOAP::Lite;
use OpalServices;
use OpalTypes;

$service_url = "@OPAL@";
$refresh = 60;

# start the response form
sub printheaders {
print <<END; 
Content-type: text/html

<HTML>
<HEAD>
<META HTTP-EQUIV="Refresh" CONTENT="$refresh">
<TITLE> MEME - Query Job Status </TITLE>
</HEAD>
<BODY BACKGROUND=\"../images/bkg.jpg\">
<HR>
END
}

$jobid = param('jobid');

my $meme = OpalServices->new(service_url => $service_url);
my $status = $meme->queryStatus($jobid);

if (eval {$status->fault}) {
  print "<h2>Web Server Error!</h2>";
  print "<p>The following information may help your system administrator ";
  print "solve the problem</p>";
  print "String:".$status->faultstring."<br>";
  print "Code:".$status->faultcode."<br>";
} else { # our soap call didn't fail
  # find out what our status is
  $resp_code = $status->getCode();
  $resp_msg = $status->getMessage();
  $out_url = $status->getBaseURL();
  if ($resp_code==8) { # GramJob.STATUS_DONE
    print redirect(-uri=>$out_url,-status=>302);
  } elsif ($resp_code==4) { # GramJob.STATUS_FAILED
    &printheaders;
    print "<h2>Job Failed</h2><br><hr><br>";
    print "The output from your job will be found here: ";
    print "<a href=\"$out_url\">$out_url</a><br>";
    print "<p>The following information may help your system administrator ";
    print "solve the problem</p>";
    print "Message: $resp_msg<br>";
    print "Output code: $resp_code<br>";
  } else {
    &printheaders;
    print "<h2>$resp_msg</h2><br><hr><br>";
    print "When your job finishes, the output will be found here: ";
    print "<a href=\"$out_url\">$out_url</a><br>";
    print "<br>You can bookmark this link for latter reference.<br>";
    print "<br>The status of your job will be checked again in $refresh seconds.<br>";
    print "<p>The following information may help your system administrator ";
    print "solve any problems that occur:</p>";
    print "Message: $resp_msg<br>";
    print "Output code: $resp_code<br>";
  }
}

print "
<HR>
</BODY>
</HTML>
";

exit(0);
