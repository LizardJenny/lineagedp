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


if __name__ == "__main__":
    unittest.main()
