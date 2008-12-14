#!/usr/bin/perl

# This script is  a simple example  of using WWW::Mechanize to automate posting
# to a CGI backed web form and testing the response for correctness

use strict;
use WWW::Mechanize;

# Get the MEME input form.
my $url = 'http://rankprop.gs.washington.edu/tomcat/meme/cgi-bin/meme.cgi';
my $mech = WWW::Mechanize->new(autocheck=>1);

# Fill in the form fields
$mech->get($url);
$mech->field('address', 'cegrant@u.washington.edu');
$mech->field('address_verify', 'cegrant@u.washington.edu');
$mech->field('datafile', '../common/crp0.fasta'); # Need full path?
my $results = $mech->click("target_action");

# Should be able to get to the results page by following the first link,
# and refreshing until results are ready.
$results = $mech->follow_link(n=>1);
while ($results->content !~  m{<meta .* content=\"0;url=(http://[^\"]+)}) {
  print "sleeping ...\n";
  sleep 10;
  $results = $mech->reload();
}
# Get the url to the result page.
$results->content =~  m{<meta .* content=\"0;url=(http://[^\"]+)};
$url = $1;
$results = $mech->get($url);

# The first link on the results page will take us to the
# HTML version of th results.
$results = $mech->follow_link(n=>1);
print $results->code, " ", $results->message, "\n";
print $mech->content;
