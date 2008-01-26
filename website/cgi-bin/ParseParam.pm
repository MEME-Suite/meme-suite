##!/usr/bin/perl
##
## ParseParam.pm made from ParseParam.pm.in by make
##
## $Id:$
##
## $Log$
##

sub parseParameters {
    my($key, $val, @in);

    if ($ENV{'REQUEST_METHOD'} eq "GET") {
        $in = $ENV{'QUERY_STRING'};
	@in = split(/&/,$in);
    } elsif ($ENV{'REQUEST_METHOD'} eq "POST") {
	if($ENV{'CONTENT_TYPE'} =~ /multipart\/form-data; boundary=(\S*)/) {
	    error("Content to long!") if $ENV{'CONTENT_LENGTH'} > 1000000;
	    my($bound) = $1;
	    my($key) = "";
	    my($val) = "";
	    while(<>) {
		if (/$bound/) {
		    chop $val;
		    chop $val;
		    $PARAMETERS{$key} = $val if $val;
#      errorMessage("parsing:$key v:$val") if $val;
		    $key = "";
		    $val = "";
		} elsif (!$val && /^\s*$/) {
		} elsif($key) {
		    $val .= $_;
		} elsif (/^Content-Disposition: form-data; name=\"(\S*)\"/) {
		    $key = uc $1;
		}
	    }
	    return;
	}
        read(STDIN,$in,$ENV{'CONTENT_LENGTH'});
	@in = split(/&/,$in);
    } else {
	@in = @ARGV;
    }      
    
    foreach $_ (@in) {
        # Convert plus's to spaces
        s/\+/ /g;
        
        # Split into key and value.  
        ($key, $val) = split(/=/, $_, 2); # splits on the first =.
        
        # Convert %XX from hex numbers to alphanumeric
        $key =~ s/%(..)/pack("c",hex($1))/ge;
        $val =~ s/%(..)/pack("c",hex($1))/ge;
        
	# Remove |'s for security reasons
#	$key =~ s/[\|&]//g;
#	$val =~ s/[\|&]//g;

        # Associate key and value
        $PARAMETERS{uc $key} = $val;
    }
}

1;
