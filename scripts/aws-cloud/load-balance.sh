#!/bin/bash

nohup starcluster -c meme-web-starcluster-config loadbalance -d -D /home/meme-data/starcluster-stats/meme-web-server.csv -n 2 -m 7 memewebcluster > /home/meme-data/starcluster-stats/nohup.out &
