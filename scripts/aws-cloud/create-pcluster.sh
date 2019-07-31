#!/bin/bash

# NOTE THIS SCRIPT CURRENTLY ONLY WORKS IF NO CLUSTERS ARE CURRENTLY RUNNING
usage="Usage: $0 test|primary|alternate"
# Handle command line arguments
if [ "$#" -ne 1 ]
then
  echo $usage
  exit 1
else
  case "$1" in
    "test")
       server_name=$1
       ;;
    "primary")
      server_name=$1
      ;;
    "alternate")
      echo "Alternate not implemented yet."
      exit 1
      ;;
    *)
    echo $usage
    exit 1;
  esac
fi 

# Create cluster
pcluster create -c meme-web-aws-pcluster-config -t $server_name-meme-cluster $server_name-meme-cluster
if [ $? -ne 0  ]
then
  echo "Cluster creation failed!"
  exit 1
fi

# Retreive instance id of Master for cluster
# FIXME THIS ONLY WORKS IF THE CLUSTER WE JUST CREATED IS OUR ONLY RUNNING CLUSTER
instance_id=$(aws ec2 describe-instances --filter 'Name=tag:Name,Values=Master' \
                                                  'Name=instance-state-name,Values=running' \
                                         --query 'Reservations[*].Instances[*].[InstanceId]' \
                                         --output text)
if [ $? -ne 0  ] || [ -z $instance_id ]
then
  echo "Failed to obtain instance id."
  if [ -z $instance_id ]
  then
    echo "Has the cluster been created?"
  fi
  exit 1
else
  echo "Instance Id: $instance_id"
fi

# Associate Master with Elastic IP
case "$server_name" in
  "test")
    elastic_ip=52.26.42.216
    ;;
  "primary")
    elastic_ip=52.24.237.250
    ;;
  "alternate")
    elastic_ip=52.43.102.198
    ;;
  *)
    echo "Invalid server name: $server_name."
    exit 1
    ;;
esac
aws ec2 associate-address --instance-id $instance_id --public-ip $elastic_ip
if [ $? -ne 0  ]
then
  echo "Failed to associate elastic IP $elastic_ip with instance $instance_id."
  exit 1
else
  echo "Associated elastic IP $elastic_ip with instance $instance_id."
fi

# Retreive security group id for Master node
sg_id=$(aws ec2 describe-security-groups --output text|grep Master|awk '{print $8;}')
if [ $? -ne 0  ]
then
  echo "Failed to obtain security group id."
  exit 1
else
  echo "Security group Id: $sg_id"
fi
# Enable security group ingress using HTTP to master from all addresses
aws ec2 authorize-security-group-ingress --group-id $sg_id --protocol tcp \
                                          --port 80 --cidr 0.0.0.0/0
if [ $? -ne 0  ]
then
  echo "Failed to authorize HTTP ingress for securty group $sg_id."
  exit 1
fi

