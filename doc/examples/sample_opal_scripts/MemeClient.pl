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
  $fasta, $inputFile, $status, $statuscode, $jobid, $output_dir, $output, $outfile);

# Set the location of our service as well as the name of the FASTA file to input
# A list of NBCR services can be found at http://ws.nbcr.net/opal2/dashboard?command=serviceList
$location = "http://ws.nbcr.net/opal2/services/MEME_4.9.0";
$fastaFile = "./crp0.fasta";

# Instantiate a new service object to interact with.  Pass it the service location
$memeService = OpalServices->new(service_url => $location);

# Make a remote invocation using the service object to retrieve the application metadata
# including the usage statement.
$result = $memeService->getAppMetadata();
print "App Metadata:\n";
print "\tUsage: ", $result->getUsage(),"\n";
print "\tInfo:\n";
print $result->getInfo(), "\n";

# Similar invocation for getting the application configuration
$result = $memeService->getAppConfig();
print "\nApp Config:\n";
print "\tBinary Location: ", $result->getBinaryLocation(),"\n";
print "\tDefault Args: ", $result->getDefaultArgs(),"\n";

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

# Create output directory
$output_dir = "meme_out";
mkdir $output_dir;

# Retreive output object
$output = $memeService->getOutputs($jobid);

# The MEME services writes stdout and stderr to
# files that don't show up in the list of output
# files, so we handle stdout and stderr separately.
print "Downloading standard out\n";
$req = OutputsByNameInputType->new($jobid, "stdout.txt");
$result = $memeService->getOutputAsBase64ByName($req);
$outfile = catfile($output_dir, "stdout.txt");
sysopen($fh, $outfile, O_CREAT | O_TRUNC | O_WRONLY);
print $fh $result;
close $fh;

print "Downloading standard error\n";
$req = OutputsByNameInputType->new($jobid, "stderr.txt");
$result = $memeService->getOutputAsBase64ByName($req);
$outfile = catfile($output_dir, "stderr.txt");
sysopen($fh, $outfile, O_CREAT | O_TRUNC | O_WRONLY);
print $fh $result;
close $fh;

# Download all other output files
print "\nDownloading output files - : \n";
my @list = $output->getFiles();
foreach (@list) {
  my $name = $_->getName();
  print "\t", $name, ": ", $_->getURL(),"\n";
  $req = OutputsByNameInputType->new($jobid, $name);
  $result = $memeService->getOutputAsBase64ByName($req);
  $outfile = catfile($output_dir, $name);
  sysopen($fh, $outfile, O_CREAT | O_TRUNC | O_WRONLY);
  print $fh $result;
  close $fh;
}

exit 0;
