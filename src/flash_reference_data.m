function ref = flash_reference_data()
%FLASH_REFERENCE_DATA  Per-flash sounding heights (0, -10, -20 C) and radar max-dBZ@-20C lat/lon.
%  Source: KSC_Strike_Data.xlsx (Overview sheet; each flash sheet, cells C3/D3); -10C heights from
%  sounding_freezing_levels.py.  Values as of 2026-10-08, copied from the v3 NoSweep scripts.
%  Add a row for every new flash; a NaN triggers a hard error rather than a silently wrong bound.
    ref = containers.Map();
    ref('KSC_20180809_F1') = struct('sounding_0C_m',4635.5,'sounding_neg10C_m',6417.7,'sounding_neg20C_m',8011.9,'radar_lat',28.506996,'radar_lon',-80.658806);
    ref('KSC_20190726_F1') = struct('sounding_0C_m',4488.9,'sounding_neg10C_m',6583.7,'sounding_neg20C_m',8171.5,'radar_lat',28.492687,'radar_lon',-80.672424);
    ref('KSC_20220606_F1') = struct('sounding_0C_m',4595.4,'sounding_neg10C_m',6183.1,'sounding_neg20C_m',7716.3,'radar_lat',28.479893,'radar_lon',-80.662582);
    ref('KSC_20220618_F1') = struct('sounding_0C_m',4191.0,'sounding_neg10C_m',6272.5,'sounding_neg20C_m',7888.2,'radar_lat',28.499657,'radar_lon',-80.664207);
    ref('KSC_20230620_F1') = struct('sounding_0C_m',4053.8,'sounding_neg10C_m',5898.8,'sounding_neg20C_m',7566.2,'radar_lat',28.520435,'radar_lon',-80.616631);
    ref('KSC_20230620_F2') = struct('sounding_0C_m',4053.8,'sounding_neg10C_m',5898.8,'sounding_neg20C_m',7566.2,'radar_lat',28.530115,'radar_lon',-80.674919);
    ref('KSC_20230808_F1') = struct('sounding_0C_m',5038.2,'sounding_neg10C_m',6957.4,'sounding_neg20C_m',8346.8,'radar_lat',28.521620,'radar_lon',-80.645462);
    ref('KSC_20230808_F2') = struct('sounding_0C_m',5038.2,'sounding_neg10C_m',6957.4,'sounding_neg20C_m',8346.8,'radar_lat',28.521620,'radar_lon',-80.645462);
    ref('KSC_20260811_F1') = struct('sounding_0C_m',5037.2,'sounding_neg10C_m',6604.0,'sounding_neg20C_m',8197.5,'radar_lat',28.521301,'radar_lon',-80.681541);
    ref('KSC_20260905_F1') = struct('sounding_0C_m',4824.0,'sounding_neg10C_m',6620.3,'sounding_neg20C_m',8389.0,'radar_lat',28.510958,'radar_lon',-80.650551);
end
