# This script submits a FASTA file to the MEME web service at NBCR
# and downloads the resulting output to the directory meme_out.
# Based on the script pdb2pqrclient.pl included in the 1.92 Opal-Perl
# toolkit, available at http://opal.nbcr.net/

use strict;
use warnings;

# Import the Opal libraries
use OpalServices;
use OpalTypes;

use Fcntl;
use File::Basename;
use File::Spec::Functions qw(catfile);

my ($location, $fastaFile, $memeService, $result, $req, $commandline, $fh,
  $fasta, $inputFile, $status, $statuscode, $jobid, $output_dir, $index_url);

# Set the location of our service as well as the name of the FASTA file to input
# A list of NBCR services can be found at http://ws.nbcr.net/opal2/dashboard?command=serviceList
$location = "http://nbcr-222.ucsd.edu/opal2/services/MEME_4.9.1";
$fastaFile = "./crp0.fasta";

# Instantiate a new service object to interact with.  Pass it the service location
$memeService = OpalServices->new(service_url => $location);

# Make a remote invocation using the service object to retrieve the application metadata
# including the usage statement.
print "App Metadata:\n";
$result = $memeService->getAppMetadata();
print "\tUsage: ", $result->getUsage(),"\n";
print "\tInfo:\n";
print $result->getInfo(), "\n";

# Similar invocation for getting the application configuration
print "\nApp Config:\n";
$result = $memeService->getAppConfig();
print "\tBinary Location: ", $result->getBinaryLocation(),"\n";
print "\tDefault Args: ", (defined($result->getDefaultArgs()) ? $result->getDefaultArgs() : ""),"\n";

# Instantiate a new job request
$req = JobInputType->new();

# Set the command-line arguments for the job.
#
#meme_webservice [options] <sequences>
#
#  Options: 
#    -alpha [dna|protein]      The alphabet of the sequences. Default: dna
#    -mod [oops|zoops|anr]     The expected number of motif repeats per sequence.
#                              Default: zoops
#    -nmotifs <count>          The number of motif to find. Default: 3
#    -minw <width>             The minimum width of the motif. Default: 6
#    -maxw <width>             The maximum width of the motif. Default: 50
#    -minsites <num>           The minimum number of sites per motif.
#    -maxsites <num>           The maximum number of sites per motif.
#    -bfile <file>             A background file.
#    -neg <file>               A negative sequences set, for generating PSPs.
#    -norevcomp                Restrict sites to only given strand.
#    -pal                      Only find palindromes.
#    -help                     Show this brief help message.
#
# Use DNA alphabet, and find 3 motifs.
$commandline = "-alpha dna -nmotifs 3 -mod zoops $fastaFile";
$req->setArgs($commandline);

# Set name and content of input file.
# Only one input file is used, the FASTA file.
#open MYFILE, $fastaFile;
sysopen($fh, $fastaFile, O_RDONLY);
$fasta = do {local $/; <$fh>};
$inputFile = InputFileType->new($fastaFile, $fasta);

# Attache input file to job.
$req->setInputFile($inputFile);

# Launch the job and retrieve job ID
$result = $memeService->launchJob($req);
print "Job Launched:\n";
print "\tCode: ", $result->getCode(),"\n";
print "\tMessage: ", $result->getMessage(),"\n";
print "\tBase URL: ", $result->getBaseURL(),"\n";

# Loop until job is complete (GRAM status 8 = Finished)
$statuscode = 0;
$jobid = $result->getJobID();
while ($statuscode != 8) {
  $status = $memeService->queryStatus($jobid);
  $statuscode=$status->getCode();
  print "Query Status:\n";
  print "\tCode: ", $status->getCode(),"\n";
  print "\tMessage: ", $status->getMessage(),"\n";
  print "\tBase URL: ", $status->getBaseURL(),"\n";
  last if $statuscode == 8;
  sleep(5);
}

# Download the output files for the job.
print "\nDownloading Outputs (using wget):\n\n";
$output_dir = "meme_out";
$index_url = $status->getBaseURL() . "/index.html";
# recursive, no clobber, no host directories, skip creating containing folder,
# put everying in the $output_dir folder, download $index_url
`wget -r -nc -p -np -nH --cut-dirs=1 -P $output_dir $index_url`;

print "\nJob Complete\n\n";

exit 0;
