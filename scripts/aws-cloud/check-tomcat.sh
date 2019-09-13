#!/bin/bash

# check if Tomcat is running
pgrep java  &>/dev/null && exit 0 
mail -s 'Tomcat seems to be down on http://meme-suite.org' -r meme@meme-suite.org -t cegrant@uw.edu tlawbailey@gmail.com <<EOF
Tomcat doesn't show up in the list of running processes.
It may not be running!

EOF
