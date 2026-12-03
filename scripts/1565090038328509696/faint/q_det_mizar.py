import sys, math; sys.path.insert(0, sys.argv[1]); from wsa import wsa
O = sys.argv[2]
ra0, de0 = 200.98246, 54.92525
c = math.cos(math.radians(de0)); hw = 6.6/60
q = f"""SELECT d.objID, d.multiframeID, d.extNum, d.filterID, m.mjdObs, d.ra, d.dec, d.x, d.y, d.xErr, d.yErr, d.aperMag3, d.aperMag3Err, d.class, d.ppErrBits
 FROM uhsDetection d JOIN Multiframe m ON d.multiframeID=m.multiframeID
 WHERE d.ra between {ra0-hw/c} and {ra0+hw/c} and d.dec between {de0-hw} and {de0+hw}"""
b = wsa(q); print(len(b)); b.to_csv(O+'/det_mizar_6p6am.csv', index=False)
print(b.groupby(['multiframeID','extNum','filterID','mjdObs']).size())
