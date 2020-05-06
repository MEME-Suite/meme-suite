#!/bin/bash

. "/etc/parallelcluster/cfnconfig"

# Admust permissions of meme user home directory
#chown -R meme /home/meme
#chgrp -R meme /home/meme
#chmod og-w /home/meme
#chown -R meme /home/meme-data
#chgrp -R meme /home/meme-data
# Redirect port 80 to port 8080
# localhost/loopback
iptables -t nat -I OUTPUT -p tcp -d 127.0.0.1 --dport 80 -j REDIRECT --to-ports 8080
# external
iptables -t nat -I PREROUTING -p tcp --dport 80 -j REDIRECT --to-ports 8080
case "${cfn_node_type}" in
    MasterServer)
     /opt/torque/bin/qmgr -c "set queue batch resources_default.walltime=14400"
    ;;
    *)
    ;;
esac
