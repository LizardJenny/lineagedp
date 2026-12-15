import csv
import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import wcl  # noqa: E402


def ranking(name, code, fight, talents, gear, start=1765500000000):
    return {"name": name, "class": "Mage", "spec": "Frost", "amount": 1e6, "duration": 300000,
            "startTime": start, "bracketData": 680,
            "server": {"name": "Area 52", "region": "US"}, "guild": {"name": "G"},
            "report": {"code": code, "fightID": fight, "startTime": start - 1000},
            "talents": talents, "gear": gear}


FLAT = ranking("A", "abc", 3,
               [{"name": "Ice Lance", "talentID": 101, "points": 1},
                {"name": "Shatter", "talentID": 102, "points": 2}],
               [{"id": 5001, "name": "Hat", "permanentEnchant": 77, "gems": [{"id": 9}]},
                {"id": 0, "name": "empty"}])

TREE = ranking("B", "def", 1, None, None)
TREE.pop("talents"); TREE.pop("gear")
TREE["combatantInfo"] = {"talentTree": [{"id": 201, "nodeID": 1, "rank": 1}, {"id": 202, "rank": 0}],
                         "gear": [{"id": 6001, "gems": [{"id": 9}, {"id": 9}]}]}


class ConvertTest(unittest.TestCase):
    def test_items_flat(self):
        items = wcl.ranking_items(FLAT)
        self.assertIn(("talent:102", 2, "talents", "Shatter"), items)
        self.assertIn(("item:5001", 1, "gear", "Hat"), items)
        self.assertIn(("enchant:77", 1, "enchants", ""), items)
        self.assertIn(("gem:9", 1, "gems", ""), items)
        self.assertFalse(any(i[0] == "item:0" for i in items))

    def test_items_tree(self):
        items = wcl.ranking_items(TREE)
        self.assertEqual([i[0] for i in items if i[2] == "talents"], ["talent:201"])

    def test_convert_files(self):
        with tempfile.TemporaryDirectory() as d:
            raw = os.path.join(d, "raw")
            os.makedirs(raw)
            q = {"zone": 1, "encounter": 2, "encounterName": "Boss", "difficulty": 5,
                 "class": "Mage", "spec": "Frost", "metric": "dps"}
            for i, rs in enumerate([[FLAT, TREE], [FLAT]]):  # FLAT twice: kept once
                with open(os.path.join(raw, f"p{i}.json"), "w") as f:
                    json.dump({"rankings": rs, "hasMorePages": False, "_query": q}, f)
            n_obs, n_rows = wcl.convert(raw, d)
            self.assertEqual(n_obs, 2)
            with open(os.path.join(d, "obs.csv")) as f:
                obs = list(csv.DictReader(f))
            self.assertEqual(obs[0]["obs"], "abc-3-A-Area 52")
            self.assertEqual(obs[0]["date"], "2025-12-12")
            self.assertEqual(obs[0]["label"], "Mage-Frost")
            with open(os.path.join(d, "items.csv")) as f:
                items = list(csv.DictReader(f))
            gem = [r for r in items if r["obs"].startswith("def") and r["item"] == "gem:9"]
            self.assertEqual(gem[0]["count"], "2")  # two copies of one gem are summed
            self.assertEqual(len(items), n_rows)


def report():
    gear = lambda i: [{"id": i, "itemLevel": 680, "permanentEnchant": 5, "gems": []}]
    tree = lambda *ids: [{"id": t, "nodeID": t * 10, "rank": 1} for t in ids]
    return {
        "code": "R1", "startTime": 1765500000000, "region": {"slug": "us"},
        "guild": {"id": 7, "name": "G"},
        "fights": [{"id": 1, "encounterID": 3000, "name": "Boss", "difficulty": 5, "kill": False,
                    "startTime": 1000, "endTime": 2000},
                   {"id": 2, "encounterID": 3000, "name": "Boss", "difficulty": 5, "kill": True,
                    "startTime": 3000, "endTime": 4000}],
        "masterData": {"actors": [{"id": 11, "name": "A", "server": "Area52", "subType": "Mage"},
                                  {"id": 12, "name": "B", "server": "Area52", "subType": "Priest"}]},
        "combatantInfo": [
            {"fight": 1, "sourceID": 11, "specID": 64, "talentTree": tree(1, 2), "gear": gear(50)},
            {"fight": 2, "sourceID": 11, "specID": 64, "talentTree": tree(1, 3), "gear": gear(50)},
            {"fight": 2, "sourceID": 12, "specID": 258, "talentTree": tree(9), "gear": gear(60)},
            {"fight": 99, "sourceID": 12, "specID": 258, "talentTree": tree(9), "gear": gear(60)},
        ],
    }


class ReportTest(unittest.TestCase):
    def test_fight_unit_keeps_every_pull(self):
        obs = list(wcl.report_observations(report(), unit="fight"))
        self.assertEqual(len(obs), 3)  # the event for an unknown fight is dropped

    def test_boss_day_keeps_latest_pull(self):
        obs = list(wcl.report_observations(report(), unit="boss-day"))
        self.assertEqual(len(obs), 2)
        mage = [(i, it) for i, it in obs if i["class"] == "Mage"][0]
        self.assertEqual(mage[0]["label"], "Mage-Frost")
        self.assertEqual(mage[0]["character"], "A-Area52-us")
        self.assertEqual(mage[0]["fight"], 2)
        self.assertEqual(sorted(i for i, *_ in mage[1] if i.startswith("talent")),
                         ["talent:1", "talent:3"])
        self.assertEqual(mage[0]["ilvl"], 680.0)

    def test_pick_reports_top_guilds(self):
        rs = [{"code": c, "guild": {"id": g}} for c, g in
              [("a", 1), ("b", 1), ("c", 2), ("d", None)]]
        self.assertEqual([r["code"] for r in wcl.pick_reports(rs, 1, None)], ["a", "b"])
        self.assertEqual(len(wcl.pick_reports(rs, None, None)), 4)

    def test_convert_reports_files(self):
        with tempfile.TemporaryDirectory() as d:
            rd = os.path.join(d, "reports")
            os.makedirs(rd)
            with open(os.path.join(rd, "R1.json"), "w") as f:
                json.dump(report(), f)
            n_obs, _ = wcl.convert_reports(rd, d, unit="week")
            self.assertEqual(n_obs, 2)
            with open(os.path.join(d, "obs.csv")) as f:
                self.assertEqual(list(csv.DictReader(f))[0]["date"], "2025-12-12")


if __name__ == "__main__":
    unittest.main()
