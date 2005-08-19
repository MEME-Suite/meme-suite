#!@WHICHPERL@
##
## $Id$
##
## $Log$
## Revision 1.2  2005/08/19 01:26:56  nadya
## change check_address to do email address verification.
## all functionality is there. update mast.pl and meme.pl for a new call.
##
## Revision 1.1.1.1  2005/07/25 23:25:23  nadya
## Importing from meme-3.0.14, and adding configure/make
##

#The function check email address syntax and host validity 
# returns 0 if the address is invalid, 1 on success.
sub valid_address {
    my($addr) = @_;
    my($domain, $valid);
    return(0) unless ($addr =~ /^[^@]+@([-\w]+\.)+[A-Za-z]{2,4}$/);
    $domain = (split(/@/, $addr))[1];
    $valid = 0; open(DNS, "nslookup -q=mx $domain |") || return(-1);
    while (<DNS>) {
        $line = (/^$domain.*mail exchanger/);
        $valid = 1 if (/^$domain.*\s(mail exchanger|internet address)\s=/);
    }
    return($valid);
}

$status = &valid_address($ARGV[0]);
exit $status;


