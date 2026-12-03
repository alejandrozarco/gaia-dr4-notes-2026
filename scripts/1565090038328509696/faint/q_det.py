import sys, math; sys.path.insert(0, sys.argv[1]); from wsa import wsa
O = sys.argv[2]
ra0, de0 = 201.30739, 54.98783
c = math.cos(math.radians(de0)); hw = 6.6/60
# multiframes covering
q0 = f"""SELECT d.multiframeID, d.extNum, d.filterID, m.mjdObs, count(*) as n FROM uhsDetection d JOIN Multiframe m ON d.multiframeID=m.multiframeID
 WHERE d.ra between {ra0-hw/c} and {ra0+hw/c} and d.dec between {de0-hw} and {de0+hw} GROUP BY d.multiframeID, d.extNum, d.filterID, m.mjdObs"""

q = f"""SELECT d.objID, d.multiframeID, d.extNum, d.filterID, m.mjdObs, d.ra, d.dec, d.x, d.y, d.xErr, d.yErr, d.aperMag3, d.aperMag3Err, d.class, d.ppErrBits
 FROM uhsDetection d JOIN Multiframe m ON d.multiframeID=m.multiframeID
 WHERE d.ra between {ra0-hw/c} and {ra0+hw/c} and d.dec between {de0-hw} and {de0+hw}"""
b = wsa(q); print(len(b)); b.to_csv(O+'/det_alcor_6p6am.csv', index=False)

q1 = "SELECT count(*) as n FROM uhsDetection WHERE multiframeID=9767447"; print(wsa(q1))
q2 = "SELECT multiframeID, filterID, mjdObs, frameType, filename FROM Multiframe WHERE multiframeID in (9767447, 8360775, 11107736, 13251488)"; print(wsa(q2).to_string())
