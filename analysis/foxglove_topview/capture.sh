#!/bin/bash
# usage: capture.sh <thetaOffset> <distance> <rate> <out.png> [extra topic json]
set -e
S=$(cd "$(dirname "$0")" && pwd); cd $S
TH=$1; DIST=$2; RATE=$3; OUT=$4
export NODE_PATH="/home/aakapatel/Nature Journal Article Autonomous lava tube mapping/project_website/node_modules"
python3 - "$TH" "$DIST" "${5:-{\}}" <<'P'
import json,sys
L=json.load(open('layout.json')); c=L['configById']['3D!tube']
c['cameraState'].update(thetaOffset=float(sys.argv[1]),distance=float(sys.argv[2]),targetOffset=[110.6,46.0,0])
c['topics']['/shafterx2/dlio/odom_node/pointcloud/deskewed'].update(json.loads(sys.argv[3]))
json.dump(L,open('layout_run.json','w'),indent=1)
P
pkill -f "[c]hrome-profile" || true
docker rm -f lichtblick >/dev/null 2>&1 || true
docker run -d --rm --name lichtblick -p 8085:8080 -v $S/layout_run.json:/lichtblick/default-layout.json ghcr.io/lichtblick-suite/lichtblick:latest >/dev/null
rm -rf chrome-profile; sleep 3
nohup google-chrome --headless=new --remote-debugging-port=9333 --user-data-dir=$S/chrome-profile --window-size=3000,1100 --force-device-scale-factor=2 --enable-gpu --use-angle=gl-egl --ignore-gpu-blocklist --no-first-run "http://localhost:8085/?ds=foxglove-websocket&ds.url=ws%3A%2F%2Flocalhost%3A8765" > chrome.log 2>&1 &
sleep 12
node cdp.js eval "(()=>{const b=document.querySelector('[data-testid=sidebar-close-left]'); b.click(); return 'closed'})()"
docker exec nvidia-stage_cuda-run-a8d481c59369 bash -c "source /opt/ros/humble/setup.bash; cd /home/aakapatel/rosbags/LavaTube_Iceland/April2025/Iceland_Apr_25/day2/first_long_flight && timeout 700 ros2 bag play first_long_flight.db3 --rate $RATE --topics /shafterx2/dlio/odom_node/pointcloud/deskewed /tf /tf_static >/dev/null 2>&1"
sleep 3
node cdp.js shot $OUT
