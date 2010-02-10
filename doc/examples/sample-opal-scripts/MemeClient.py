import sys
import time
import urllib

from AppService_client import \
     AppServiceLocator, getAppMetadataRequest, launchJobRequest, \
     queryStatusRequest, getOutputsRequest, \
     launchJobBlockingRequest, getOutputAsBase64ByNameRequest
from AppService_types import ns0
from os import mkdir
from ZSI.TC import String

baseURL = "http://ws.nbcr.net/"

# Retrieve a reference to the MEME 4.3 AppServicePort
appLocator = AppServiceLocator()
appServicePort = appLocator.getAppServicePort(baseURL + "opal2/services/MEME_4.3.0")
    
# Set up remote job launch
req = launchJobRequest()
req._argList = "crp0.fasta -dna -nmotifs 3"
inputFiles = []
inputFile = ns0.InputFileType_Def('inputFile')
inputFile._name = 'crp0.fasta'
sampleFile = open("./crp0.fasta", "r")
sampleFileString = sampleFile.read()
sampleFile.close()
inputFile._contents = sampleFileString
inputFiles.append(inputFile)
req._inputFile = inputFiles

# Launch job, and retrieve job ID
print "Launching remote MEME job"
resp = appServicePort.launchJob(req)
jobID = resp._jobID
print "Received Job ID:", jobID

# Poll for job status
status = resp._status
print "Polling job status"
while 1:
  # print current status
  print "Status:"
  print "\tCode:", status._code
  print "\tMessage:", status._message
  print "\tOutput Base URL:", status._baseURL

  if (status._code == 8) or (status._code == 4): # STATUS_DONE || STATUS_FAILED
    break

  # Sleep for 30 seconds
  print "Waiting 30 seconds"
  time.sleep(30)
  
  # Query job status
  status = appServicePort.queryStatus(queryStatusRequest(jobID))

# Retrieve job outputs, if execution is successful
if status._code == 8: # 8 = GramJob.STATUS_DONE
  print "Retrieving MEME output metadata: "
  resp = appServicePort.getOutputs(getOutputsRequest(jobID))

  # Retreive each output file and save to local directory.
  output_dir = 'meme_out'
  mkdir(output_dir);
  urlopener = urllib.FancyURLopener({})
  print "\tStandard Output:", resp._stdOut, "\n", \
    "\tStandard Error:", resp._stdErr
  if (resp._outputFile != None):
    # Loop for all the output files.
    for outputFile in resp._outputFile:
      # List of output files include 'bin' directory which we should skip.
      if outputFile._name != 'bin':
        print "\t" + outputFile._name, ":", outputFile._url
        output = open(output_dir + '/' + outputFile._name, "w")
        input = urlopener.open(outputFile._url)
        print >>output, input.read()
        output.close()

# Set up blocking job launch
req = launchJobBlockingRequest()
req._argList = "crp0.fasta -dna -nmotifs 3"
inputFiles = []
inputFile = ns0.InputFileType_Def('inputFile')
inputFile._name = 'crp0.fasta'
sampleFile = open("./crp0.fasta", "r")
sampleFileString = sampleFile.read()
sampleFile.close()
inputFile._contents = sampleFileString
inputFiles.append(inputFile)
req._inputFile = inputFiles

# Launch a blocking job
print "Launching blocking MEME job"
resp = appServicePort.launchJobBlocking(req)
print "Status:", resp._status._code, "-", resp._status._message
print "Base Output URL:", resp._status._baseURL
import pdb

# Retrieve job outputs, if execution is successful
if resp._status._code == 8: # 8 = GramJob.STATUS_DONE
    out = resp._jobOut
    pdb.set_trace()
    print "\tStandard Output:", out._stdOut, "\n", \
      "\tStandard Error:", out._stdErr
    if (out._outputFile != None):
      for outputFile in out._outputFile:
        print "\t" + outputFile._name, ":", outputFile._url
        output = open(output_dir + '/' + outputFile._name + 'a', "w")
        input = urlopener.open(outputFile._url)
        print >>output, input.read()
        output.close()
