#!/bin/bash
# usage: aws_launch.sh USERDATA_FILE NAME [TYPE] [REGION] [spot]   (terminate on shutdown, IMDSv2)
set -euo pipefail
# uses your default AWS credentials
A=aws
UD=$1; NAME=$2; [[ $NAME == human15-* ]] || { echo "name must start with human15-"; exit 1; }; TYPE=${3:-c7a.16xlarge}; R=${4:-us-east-1}; MKT=${5:-ondemand}
AMI=$($A ec2 describe-images --region $R --owners 099720109477 \
  --filters 'Name=name,Values=ubuntu/images/hvm-ssd-gp3/ubuntu-noble-24.04-amd64-server-*' Name=state,Values=available \
  --query 'sort_by(Images,&CreationDate)[-1].ImageId' --output text)
echo "AMI $AMI" >&2
EXTRA=()
[ "$MKT" = spot ] && EXTRA=(--instance-market-options 'MarketType=spot,SpotOptions={SpotInstanceType=one-time,InstanceInterruptionBehavior=terminate}')
$A ec2 run-instances --region $R --image-id $AMI --instance-type $TYPE --count 1 "${EXTRA[@]}" \
  --instance-initiated-shutdown-behavior terminate --metadata-options HttpTokens=required \
  --block-device-mappings "DeviceName=/dev/sda1,Ebs={VolumeSize=${VOL:-30},VolumeType=gp3,DeleteOnTermination=true}" \
  --user-data file://$UD \
  --tag-specifications "ResourceType=instance,Tags=[{Key=Name,Value=$NAME},{Key=project,Value=sparced-emu}]" \
  --query 'Instances[0].InstanceId' --output text
