import { describe, expect, it } from 'vitest'
import { getInventoryStockTableSortValue } from '~/components/inventory/stock-table/inventory-stock-table.values'
import type { InventoryStockListItem } from '~/types/inventory'
import { getStockProjectName } from '~/utils/inventoryStockProject'

const t = (key: string): string => key

describe('getStockProjectName', () => {
  it('returns the name of the project', () => {
    expect(getStockProjectName({ project: { id: 4, name: '2026_snl_aceto_cloneorder' } })).toBe(
      '2026_snl_aceto_cloneorder',
    )
  })

  it('returns null without a project', () => {
    expect(getStockProjectName({ project: null })).toBeNull()
  })

  it('returns null for a project with an empty name', () => {
    expect(getStockProjectName({ project: { id: 4, name: '  ' } })).toBeNull()
  })
})

describe('stock table project column', () => {
  it('shows the project name', () => {
    const stock = { id: 14, project: { id: 4, name: 'Aceto' } } as InventoryStockListItem

    expect(getInventoryStockTableSortValue(stock, 'project', t)).toBe('Aceto')
  })

  it('shows the placeholder for a stock entry without a project', () => {
    const stock = { id: 14, project: null } as InventoryStockListItem

    expect(getInventoryStockTableSortValue(stock, 'project', t)).toBe('inventory.stock_table.values.none')
  })
})
