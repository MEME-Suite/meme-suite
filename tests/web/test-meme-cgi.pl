#!/usr/bin/perl

# This script is uses WWW::Mechanize to automate testing of the MEME
# submission web form and CGI script. 

use strict;
use WWW::Mechanize;

if ($#ARGV != 1) {
  die "Usage: test-meme-cgi.pl <url> <email address>\n";
}

# Set up the Mechanize agent
my $mech = WWW::Mechanize->new();

# Get the MEME input form.
my $url = $ARGV[0];
my $results = eval {$mech->get($url)};
if ($results) {
  printf STDERR "Read initial URL.\n";
}
else {
  die "FAILURE: Unable to read starting URL. $@\n";
}

# Check that the form was returned
my $number = 1; # Should be only form on the page.
my $form = $mech->form_number($number);
if (! $form) {
  die "FAILURE: form not found on starting URL.\n";
}

# Fill in the form fields
my $email_contact = "$ARGV[1]";
$mech->field('address', $email_contact);
$mech->field('address_verify', $email_contact);
$mech->field('datafile', '../common/crp0.fasta');
$results = eval {$mech->click("target_action")};
if ($results) {
  printf STDERR "Submitted form.\n";
}
else {
  die "FAILURE: Unable to submit form. $@\n";
}

# Should be able to get to the results page by following the first link,
# and refreshing until results are ready.
$results = eval {$mech->follow_link(n=>1)};
if (!$results) {
  die "FAILURE: Unable to follow link to results. $@\n";
}
else {
  printf STDERR "Followed link to results.\n";
}
while ($results->content !~  m{<meta .* content=\"0;url=(http://[^\"]+)}) {
  print "Sleeping ...\n";
  sleep 10;
  $results = $mech->reload();
  if ($results->code != 200) {
    die "FAILURE: Unable to refresh results: $results->code.\n";
  }
  else {
    printf STDERR "Refreshed results.\n";
  }
}
# Get the url to the result page.
$results->content =~  m{<meta .* content=\"0;url=(http://[^\"]+)};
$url = $1;
$results = $mech->get($url);

# The first link on the results page will take us to the
# HTML version of th results.
$results = eval {$mech->follow_link(n=>1)};
if (!$results) {
  die "FAILURE: Unable to follow link to results. $@\n";
}
else {
  printf STDERR "Followed link to results.\n";
}
print $results->code, " ", $results->message, "\n";
